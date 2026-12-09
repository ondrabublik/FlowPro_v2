package flowpro.user.equation;

import flowpro.api.ElementData;
import flowpro.api.Equation;
import flowpro.api.FlowProProperties;
import java.io.FileOutputStream;
import java.io.IOException;
import java.util.Arrays;

/**
 * Incompressible RANS equations with a two-equation k-omega turbulence model.
 *
 * Unknowns W = (p, u, k, w~), w~ = ln(omega) (Bassi et al., Comput. Fluids 34,
 * 2005). The isotropic part 2/3 k of the Reynolds stress is contained in the
 * pressure (p is the modified pressure p + 2/3 k; k = 0 at walls, so the wall
 * pressure and forces are not affected).
 *
 * Variants (parameter variant): SST (default, Menter SST-2003) or Wilcox2006,
 * see the compressible model NavierStokesKOmega.
 *
 * Solver units: lengths in lRef, velocity in |VIn|, nu = 1/Re, k in |VIn|^2,
 * omega in |VIn|/lRef, nu_t = k/omega.
 *
 * Wall: k = 0, omega = omWallFactor * 6 nu / (beta1 y1^2) (Menter), y1 = height
 * of the first cell.
 *
 * omegaForm = regularized: the last unknown is w^ = ln(omega) - g, where
 * g = ln(omegaIn + 6 nu / (beta1 y^2)) contains the singular behaviour of
 * omega at the wall (the idea of Tomboulides et al., Int. J. Heat Fluid Flow
 * 72, 2018, here applied to ln(omega)). The wall condition is w^ = 0, it does
 * not depend on the mesh. With |grad y| = 1 and lap y = 0 the viscous terms of g
 * are nu (|grad g|^2 + lap g) = beta1 theta omega_v, omega_v = 6 nu / (beta1 y^2),
 * theta = omega_v / (omegaIn + omega_v). Near the wall, they give together
 * with the destruction beta1 omega_v (1 - exp(w^)), which drives w^ to zero.
 * The turbulent flux sigma nu_t grad g stays in the diffusive flux. The
 * solution files (W.txt, We.txt) of the two forms are not interchangeable.
 */
public class IncompressibleNavierStokesKOmega implements Equation {

    protected class BoundaryType {

        static final int WALL = -1;
        static final int INLET = -2;
        static final int OUTLET = -3;
        static final int INVISCID_WALL = -4;
    }

    // bounds of w~ = ln(omega) when omega is evaluated, only against overflow:
    // a tight upper bound freezes the destruction -beta omega and an
    // overshoot of w~ then grows without limit (driven by |grad w~|^2)
    protected static final double OMT_MIN = -300;
    protected static final double OMT_MAX = 300;
    protected static final double D_MIN = 1e-12;

    protected static final int SST = 0;
    protected static final int WILCOX2006 = 1;
    protected int variant;

    protected int dim;
    protected int nEqs;

    protected double Re;

    // reference values
    protected double lRef;
    protected double pRef;
    protected double velocityRef;
    protected double tRef;
    protected double rho;

    protected double[] VIn;
    protected double pOut;

    // inlet turbulence (solver units)
    protected double kIn;
    protected double omIn;
    protected double omWallFactor;
    // bounds of the gradient sources of the w~ equation relative to the destruction
    // beta rho omega (0 = off): (mu + sigma_w mu_t)|grad w~|^2 and the cross diffusion CD/omega
    protected double gradOmegaLimit;
    protected double crossDiffusionLimit;
    // true: the last unknown is w^ = ln(omega) - g(y) (omegaForm = regularized)
    protected boolean regularized;
    // true: grad k of the limited k (zero for k < 0) in the cross diffusion and F1
    protected boolean limitGradK;
    // true: k in F1 at least 1e-6 kIn (also with limitGradK); otherwise F1 = 0 for k <= 0 even at the wall
    protected boolean kF1Floor;
    // true: the tangential velocity, k and w~ are upwinded (convectiveFluxType = upwind)
    protected boolean upwind;
    // the factor of grad k rises from 0 to 1 between k = 0 and gradKWidth * kIn
    protected double gradKWidth;

    // SST constants (set 1 inner, set 2 outer)
    protected double a1 = 0.31, betaStar = 0.09, kappaK = 0.41;
    protected double sk1 = 0.85, sw1 = 0.5, beta1 = 0.075;
    protected double sk2 = 1.0, sw2 = 0.856, beta2 = 0.0828;
    protected double gamma1, gamma2;
    protected double prodLimit = 10;

    // Wilcox 2006 constants
    protected double wAlpha = 13.0 / 25, wBeta0 = 0.0708, wSk = 0.6, wSw = 0.5, wSd = 1.0 / 8, wClim = 7.0 / 8;

    @Override
    public int dim() {
        return dim;
    }

    @Override
    public int nEqs() {
        return nEqs;
    }

    @Override
    public boolean isConvective() {
        return true;
    }

    @Override
    public boolean isDiffusive() {
        return true;
    }

    static double getOpt(FlowProProperties props, String key, double def) throws IOException {
        return props.containsKey(key) ? props.getDouble(key) : def;
    }

    @Override
    public void init(FlowProProperties props) throws IOException {
        dim = props.getInt("dimension");
        nEqs = dim + 3;

        String v = props.containsKey("variant") ? props.getString("variant") : "SST";
        switch (v.toLowerCase()) {
            case "sst":
                variant = SST;
                break;
            case "wilcox2006":
            case "wilcox":
                variant = WILCOX2006;
                break;
            default:
                throw new IOException("unknown k-omega variant " + v + " (SST or Wilcox2006)");
        }

        VIn = props.getDoubleArray("VIn");
        if (VIn.length != dim) {
            throw new IOException("VIn must have " + dim + " components");
        }
        rho = props.containsKey("density") ? props.getDouble("density") : 1;
        lRef = props.containsKey("lRef") ? props.getDouble("lRef") : 1;

        velocityRef = 0;
        for (int d = 0; d < dim; ++d) {
            velocityRef += VIn[d] * VIn[d];
        }
        velocityRef = Math.sqrt(velocityRef);
        tRef = lRef / velocityRef;
        pRef = rho * velocityRef * velocityRef;
        for (int d = 0; d < dim; ++d) {
            VIn[d] /= velocityRef;
        }

        if (props.containsKey("pOut")) {
            pOut = props.getDouble("pOut");
        } else {
            throw new IOException("outlet boundary pressure condition is not specified");
        }

        if (props.containsKey("reynolds")) {
            Re = props.getDouble("reynolds");
        } else if (props.containsKey("viscosity")) {
            // kinematic viscosity (as in the other incompressible models: Re = rho V L / viscosity)
            Re = rho * velocityRef * lRef / props.getDouble("viscosity");
        } else {
            throw new IOException("either reynolds or viscosity must be specified");
        }
        System.out.println("Reynolds number " + Re);

        a1 = getOpt(props, "a1", a1);
        betaStar = getOpt(props, "betaStar", betaStar);
        sk1 = getOpt(props, "sk1", sk1);
        sw1 = getOpt(props, "sw1", sw1);
        beta1 = getOpt(props, "beta1", beta1);
        sk2 = getOpt(props, "sk2", sk2);
        sw2 = getOpt(props, "sw2", sw2);
        beta2 = getOpt(props, "beta2", beta2);
        gamma1 = beta1 / betaStar - sw1 * kappaK * kappaK / Math.sqrt(betaStar);
        gamma2 = beta2 / betaStar - sw2 * kappaK * kappaK / Math.sqrt(betaStar);
        omWallFactor = getOpt(props, "omWallFactor", 10);
        String form = props.containsKey("omegaForm") ? props.getString("omegaForm") : "log";
        switch (form.toLowerCase()) {
            case "log":
                regularized = false;
                break;
            case "regularized":
                regularized = true;
                break;
            default:
                throw new IOException("unknown omegaForm " + form + " (log or regularized)");
        }
        String fluxType = props.containsKey("convectiveFluxType")
                ? props.getString("convectiveFluxType") : "laxFriedrichs";
        switch (fluxType.toLowerCase()) {
            case "laxfriedrichs":
                upwind = false;
                break;
            case "upwind":
                upwind = true;
                break;
            default:
                throw new IOException("unknown convectiveFluxType " + fluxType + " (laxFriedrichs or upwind)");
        }
        // the regularized form does not use this bound
        gradOmegaLimit = getOpt(props, "gradOmegaLimit", 1);
        crossDiffusionLimit = getOpt(props, "crossDiffusionLimit", 0);
        limitGradK = props.containsKey("limitGradK") && props.getBoolean("limitGradK");
        kF1Floor = props.containsKey("kF1Floor") && props.getBoolean("kF1Floor");
        gradKWidth = getOpt(props, "gradKWidth", 0.01);
        if (!(gradKWidth > 0)) {
            throw new IOException("gradKWidth must be positive");
        }

        // inlet turbulence: either Tu [%] and nu_t/nu, or k and omega directly (solver units)
        if (props.containsKey("tuIn")) {
            double tu = props.getDouble("tuIn") / 100;
            double ratio = props.getDouble("mutRatioIn");
            kIn = 1.5 * tu * tu; // |VIn| = 1
            omIn = kIn * Re / ratio;
        } else {
            kIn = props.getDouble("kIn");
            omIn = props.getDouble("omIn");
        }
        if (regularized && !(omIn > 0)) {
            throw new IOException("omegaForm = regularized needs a positive omega at the inlet");
        }
        System.out.printf("k-omega %s: kIn = %.4e, omIn = %.4e, nu_t/nu = %.3e (solver units)%n",
                variant == SST ? "SST-2003" : "Wilcox 2006", kIn, omIn, kIn / omIn * Re);
    }

    @Override
    public void setState(double dt, double t) {
    }

    @Override
    public double[] constInitCondition() {
        double[] W = new double[nEqs];
        W[0] = pOut;
        System.arraycopy(VIn, 0, W, 1, dim);
        W[dim + 1] = kIn;
        // regularized: omega = omegaIn + 6 nu / (beta1 y^2)
        W[dim + 2] = regularized ? 0 : Math.log(omIn);
        return W;
    }

    @Override
    public double[] numericalConvectiveFlux(double WL[], double WR[], double[] n, int TT, ElementData elem) {
        double[] f = new double[nEqs];

        switch (TT) {
            case (BoundaryType.WALL):
            case (BoundaryType.INVISCID_WALL):
                for (int d = 0; d < dim; d++) {
                    f[d + 1] = WR[0] * n[d];
                }
                // ALE
                double V = 0;
                for (int d = 0; d < dim; d++) {
                    V += elem.meshVelocity[d] * n[d];
                }
                f[0] += V;
                for (int j = 1; j < nEqs; j++) {
                    f[j] += V * WR[j];
                }
                break;

            case (BoundaryType.INLET):
            case (BoundaryType.OUTLET):
                f = convectiveFlux(WR, n, elem);
                break;

            default: // interior edge, Lax-Friedrichs
                double[] fL = convectiveFlux(WL, n, elem);
                double[] fR = convectiveFlux(WR, n, elem);
                double maxEigenValue = Math.max(maxEigenvalue(WL, elem), maxEigenvalue(WR, elem));
                if (upwind) {
                    // Lax-Friedrichs only for the pressure and the normal velocity; in
                    // the piecewise constant solution (order 1) of a shear layer its
                    // dissipation |u| h / 2 of the other quantities is much larger than nu
                    double un = 0;    // mean normal velocity relative to the mesh
                    double jumpN = 0; // jump of the normal velocity
                    for (int d = 0; d < dim; d++) {
                        un += ((WL[d + 1] + WR[d + 1]) / 2 - elem.meshVelocity[d]) * n[d];
                        jumpN += (WR[d + 1] - WL[d + 1]) * n[d];
                    }
                    un = Math.abs(un);
                    for (int j = 0; j < nEqs; j++) {
                        f[j] = (fL[j] + fR[j] - (j == 0 ? maxEigenValue : un) * (WR[j] - WL[j])) / 2;
                    }
                    for (int d = 0; d < dim; d++) {
                        f[d + 1] -= (maxEigenValue - un) * jumpN * n[d] / 2;
                    }
                    break;
                }
                for (int j = 0; j < nEqs; j++) {
                    f[j] = (fL[j] + fR[j] - maxEigenValue * (WR[j] - WL[j])) / 2;
                }
                break;
        }
        return f;
    }

    @Override
    public double[] convectiveFlux(double[] W, double[] n, ElementData elem) {
        double[] f = new double[nEqs];

        double V = .0;
        for (int d = 0; d < dim; ++d) {
            V += W[d + 1] * n[d];
        }
        f[0] = V;
        for (int d = 0; d < dim; ++d) {
            f[d + 1] = W[d + 1] * V + W[0] * n[d];
        }
        f[dim + 1] = W[dim + 1] * V;
        f[dim + 2] = W[dim + 2] * V;
        return f;
    }

    @Override
    public boolean isEquationsJacobian() {
        return false;
    }

    /**
     * Regularisation g(y) of ln(omega) at one point, zero for omegaForm = log.
     */
    protected class Regularisation {

        double g;          // ln(omegaIn + omega_v)
        final double[] dg; // grad g = -2 theta / y grad y
        double dg2;        // |grad g|^2 for |grad y| = 1
        double viscous;    // nu (|grad g|^2 + lap g) = beta1 theta omega_v

        Regularisation(ElementData elem) {
            dg = new double[dim];
            if (!regularized) {
                return;
            }
            // the floor acts only on the wall faces (y = 0)
            double y = Math.max(Math.max(Math.abs(elem.currentWallDistance), 1e-3 * elem.elemWallDistance), D_MIN);
            double beta = wallBeta();
            double omv = 6 / (Re * beta * y * y);
            double theta = omv / (omIn + omv);
            g = Math.log(omIn + omv);
            for (int d = 0; d < dim; d++) {
                dg[d] = -2 * theta / y * elem.wallDistanceGradient[d];
            }
            dg2 = 4 * theta * theta / (y * y);
            viscous = beta * theta * omv;
        }

        /** gradient of ln(omega) from the gradient of the unknown */
        double[] total(double[] der) {
            double[] sum = new double[dim];
            for (int d = 0; d < dim; d++) {
                sum[d] = der[d] + dg[d];
            }
            return sum;
        }
    }

    /** beta in the viscous sublayer solution omega = 6 nu / (beta y^2) */
    protected double wallBeta() {
        return variant == SST ? beta1 : wBeta0;
    }

    /** turbulence quantities at one point */
    protected static class Turb {

        double nut;   // eddy viscosity (momentum)
        double diffK; // diffusion coefficient of k, nu + sigma_k nu_t
        double diffW; // diffusion coefficient of w~
        double srcK;
        double srcW;
    }

    /**
     * k-omega closure (incompressible, div u = 0).
     *
     * @param k turbulent kinetic energy (may be negative, DG undershoot)
     * @param omt w~ = ln(omega)
     * @param J velocity gradient, J[dim*i + j] = du_i/dx_j
     * @param kDer grad k
     * @param omtDer grad w~
     * @param D wall distance
     * @param reg regularisation (w^ and its gradient are ln(omega) - g, see omtDer)
     * @param withSource evaluate the source terms
     * @param production production of k before the limiter, NaN = nu_t S^2
     */
    protected Turb closure(double k, double omt, double[] J, double[] kDer, double[] omtDer, double D,
            Regularisation reg, boolean withSource, double production) {
        Turb t = new Turb();
        double nu = 1 / Re;
        double kb = Math.max(k, 0);
        D = Math.max(Math.abs(D), D_MIN);

        // S2 = 2 S:S
        double S2 = 0;
        for (int i = 0; i < dim; i++) {
            for (int j = 0; j < dim; j++) {
                double s = 0.5 * (J[dim * i + j] + J[dim * j + i]);
                S2 += 2 * s * s;
            }
        }

        // realizable omega (Bassi et al. 2005): the Reynolds stress
        // 2/3 k I - 2 nu_t S is positive semidefinite for omega >= 3 lambda_max(S);
        // in 2D lambda_max = sqrt(S2)/2 (traceless S), in 3D the bound sqrt(S2/3).
        // Without it the production gamma S^2/omega of the w~ equation grows
        // exponentially for an undershoot of w~.
        double lamMax = dim == 2 ? 0.5 * Math.sqrt(S2) : Math.sqrt(S2 / 3);
        double om = Math.max(Math.exp(Math.min(Math.max(omt, OMT_MIN), OMT_MAX)), 3 * lamMax);
        double kw = 0;   // grad k . grad w~
        double ww = 0;   // |grad w~|^2
        double wr = 0;   // regularized: |grad w^|^2 + 2 grad w^ . grad g
        for (int d = 0; d < dim; d++) {
            kw += kDer[d] * omtDer[d];
            ww += omtDer[d] * omtDer[d];
            double der = omtDer[d] - reg.dg[d];
            wr += der * (der + 2 * reg.dg[d]);
        }
        double kF1 = kb; // k in F1
        if (limitGradK) {
            kw *= positiveKFactor(k);
        }
        if (limitGradK || kF1Floor) {
            // limit k -> 0+, otherwise F1 = 0 (and the full cross diffusion) for k <= 0 even at the wall;
            // the switch between the two F1 branches causes period-2 cycles of the Newton iteration
            kF1 = Math.max(kb, 1e-6 * kIn);
        }

        if (variant == SST) {
            double sk = Math.sqrt(kb);
            double arg2 = Math.max(2 * sk / (betaStar * om * D), 500 * nu / (D * D * om));
            double F2 = Math.tanh(arg2 * arg2);
            double omT = Math.max(om, Math.sqrt(S2) * F2 / a1);
            t.nut = kb / omT;

            double CD = Math.max(2 * sw2 * kw, 1e-20);
            double arg1 = Math.min(Math.max(sk / (betaStar * om * D), 500 * nu / (D * D * om)),
                    4 * sw2 * kF1 / (CD * D * D));
            double F1 = Math.tanh(arg1 * arg1 * arg1 * arg1);
            double sigK = F1 * sk1 + (1 - F1) * sk2;
            double sigW = F1 * sw1 + (1 - F1) * sw2;
            t.diffK = nu + sigK * t.nut;
            t.diffW = nu + sigW * t.nut;

            if (withSource) {
                double beta = F1 * beta1 + (1 - F1) * beta2;
                double gam = F1 * gamma1 + (1 - F1) * gamma2;
                double Pk = Math.min(Double.isNaN(production) ? t.nut * S2 : production,
                        prodLimit * betaStar * om * kb);
                t.srcK = Pk - betaStar * om * kb;
                // gamma / nu_t P / omega = gamma S^2 / omega
                t.srcW = gam * S2 / om
                        - beta * om
                        + (regularized ? regularizedSource(t.diffW, wr, reg)
                                : gradOmegaSource(t.diffW * ww, beta * om))
                        + crossDiffusionSource(2 * (1 - F1) * sw2 * kw / om, beta * om);
            }
        } else { // Wilcox 2006
            double omT = Math.max(om, wClim * Math.sqrt(S2 / betaStar));
            t.nut = kb / omT;
            double nutD = kb / om; // diffusion uses the unlimited omega
            t.diffK = nu + wSk * nutD;
            t.diffW = nu + wSw * nutD;

            if (withSource) {
                double fBeta = 1;
                if (dim == 3) {
                    double chi = 0;
                    for (int i = 0; i < 3; i++) {
                        for (int j = 0; j < 3; j++) {
                            double Wij = 0.5 * (J[3 * i + j] - J[3 * j + i]);
                            for (int l = 0; l < 3; l++) {
                                double Wjl = 0.5 * (J[3 * j + l] - J[3 * l + j]);
                                double Sli = 0.5 * (J[3 * l + i] + J[3 * i + l]);
                                chi += Wij * Wjl * Sli;
                            }
                        }
                    }
                    chi = Math.abs(chi / Math.pow(betaStar * om, 3));
                    fBeta = (1 + 85 * chi) / (1 + 100 * chi);
                }
                double sd = kw > 0 ? wSd : 0;
                t.srcK = (Double.isNaN(production) ? t.nut * S2 : production) - betaStar * om * kb;
                // alpha omega/k P / omega = alpha S^2 / omT
                t.srcW = wAlpha * S2 / omT
                        - wBeta0 * fBeta * om
                        + (regularized ? regularizedSource(t.diffW, wr, reg)
                                : gradOmegaSource(t.diffW * ww, wBeta0 * fBeta * om))
                        + crossDiffusionSource(sd * kw / om, wBeta0 * fBeta * om);
            }
        }
        return t;
    }

    /**
     * diffW |grad w~|^2 + nu lap g of the regularized form. The viscous part
     * of the singular terms is evaluated analytically, the turbulent part
     * sigma nu_t |grad g|^2 belongs to the flux sigma nu_t grad g.
     *
     * @param wr |grad w^|^2 + 2 grad w^ . grad g
     */
    protected double regularizedSource(double diffW, double wr, Regularisation reg) {
        return diffW * wr + (diffW - 1 / Re) * reg.dg2 + reg.viscous;
    }

    /**
     * Cross diffusion of the w~ equation, CD/omega ~ grad k . grad w~ / omega,
     * bounded in both signs by crossDiffusionLimit * destruction (0 = off).
     * The factor 1/omega makes it grow as exp(-w~): above an under-resolved
     * boundary layer (S ~ 0, so the realizable bound 3 lambda_max does not act)
     * a negative cross diffusion pushed w~ down to ~ -30 on the y+ = 13 plate.
     * On the resolved y+ = 0.8 plate the ratio to the destruction stays within
     * -3.0 ... 2.5 (bound 1 raised c_f of the compressible plate by 5-11 %).
     */
    protected double crossDiffusionSource(double cd, double destruction) {
        if (crossDiffusionLimit > 0) {
            return softBound(cd, crossDiffusionLimit * destruction);
        }
        return cd;
    }

    /**
     * Source (mu + sigma_w mu_t)|grad w~|^2 of the w~ = ln(omega) equation,
     * bounded by gradOmegaLimit * destruction. In the exact solution the ratio
     * to the destruction beta rho omega is 2/3 in the viscous sublayer
     * (omega = 6 nu/(beta y^2)) and about 0.34 in the log layer, so the bound
     * 1 is inactive where the boundary layer is resolved. Where the wall
     * value of w~ falls steeply across an under-resolved cell (y+ >> 1) the
     * term is two orders above the destruction and made w~ run away.
     */
    protected double gradOmegaSource(double gradTerm, double destruction) {
        if (gradOmegaLimit > 0) {
            return softBound(gradTerm, gradOmegaLimit * destruction);
        }
        return gradTerm;
    }

    /**
     * Factor of grad k of the limited k = max(k, 0): 0 for k <= 0, 1 for
     * k >= gradKWidth kIn, smooth in between (a switch could make the Newton
     * iterations cycle). An undershoot of k (DG) has a spurious gradient, the
     * cross diffusion divides it by the small omega of the free stream.
     */
    protected double positiveKFactor(double k) {
        double r = Math.min(Math.max(k / (gradKWidth * kIn), 0), 1);
        return r * r * (3 - 2 * r);
    }

    /**
     * Smooth bound x / (1 + (x/L)^8)^(1/8): tends to +-L for |x| >> L and
     * changes x by less than 0.5 % for |x| <= 2/3 L. A sharp min/max made
     * the Newton iterations at CFL 500 jump between the two branches (a
     * two-step cycle of the residual on the y+ = 13 plate).
     */
    static double softBound(double x, double L) {
        if (!(L > 0)) {
            return 0;
        }
        double r = x / L;
        double r2 = r * r;
        double r4 = r2 * r2;
        return x / Math.pow(1 + r4 * r4, 0.125);
    }

    protected double[] velocityJacobian(double[] dW) {
        double[] J = new double[dim * dim];
        for (int d = 0; d < dim; ++d) {
            for (int f = 0; f < dim; ++f) {
                J[dim * d + f] = dW[f * nEqs + d + 1];
            }
        }
        return J;
    }

    protected double[] gradient(double[] dW, int m) {
        double[] g = new double[dim];
        for (int d = 0; d < dim; ++d) {
            g[d] = dW[d * nEqs + m];
        }
        return g;
    }

    @Override
    public double[] diffusiveFlux(double[] W, double[] dW, double[] n, ElementData elem) {
        double[] J = velocityJacobian(dW);
        double[] kDer = gradient(dW, dim + 1);
        double[] omtDer = gradient(dW, dim + 2);
        Regularisation reg = new Regularisation(elem);
        Turb t = closure(W[dim + 1], W[dim + 2] + reg.g, J, kDer, reg.total(omtDer), elem.currentWallDistance,
                reg, false, Double.NaN);
        double nuEff = 1 / Re + t.nut;

        double[] flux = new double[nEqs];
        for (int d = 0; d < dim; d++) {
            for (int f = 0; f < dim; f++) {
                flux[f + 1] += nuEff * (J[dim * d + f] + J[dim * f + d]) * n[d];
            }
            flux[dim + 1] += t.diffK * kDer[d] * n[d];
            // regularized: the viscous part of the flux of g is in the source
            flux[dim + 2] += (t.diffW * omtDer[d] + (t.diffW - 1 / Re) * reg.dg[d]) * n[d];
        }
        return flux;
    }

    @Override
    public double[] numericalDiffusiveFlux(double Wc[], double dWc[], double[] n, int TT, ElementData elem) {
        double[] flux = diffusiveFlux(Wc, dWc, n, elem);
        if (TT < -1) {
            Arrays.fill(flux, .0);
        }
        return flux;
    }

    @Override
    public boolean isSourcePresent() {
        return true;
    }

    @Override
    public double faceProduction(double[] W, double[] dW, double[] jump, double[] n, ElementData elem) {
        // the same closure as in diffusiveFlux
        double[] J = velocityJacobian(dW);
        Regularisation reg = new Regularisation(elem);
        Turb t = closure(W[dim + 1], W[dim + 2] + reg.g, J, gradient(dW, dim + 1),
                reg.total(gradient(dW, dim + 2)), elem.currentWallDistance, reg, false, Double.NaN);
        double power = 0;
        for (int d = 0; d < dim; d++) {
            for (int f = 0; f < dim; f++) {
                power += t.nut * (J[dim * d + f] + J[dim * f + d]) * n[d] * jump[f + 1];
            }
        }
        return power;
    }

    @Override
    public double[] sourceTerm(double[] W, double[] dW, ElementData elem) {
        return sourceTerm(W, dW, Double.NaN, elem);
    }

    @Override
    public double[] sourceTerm(double[] W, double[] dW, double production, ElementData elem) {
        double[] J = velocityJacobian(dW);
        double[] kDer = gradient(dW, dim + 1);
        double[] omtDer = gradient(dW, dim + 2);
        Regularisation reg = new Regularisation(elem);
        Turb t = closure(W[dim + 1], W[dim + 2] + reg.g, J, kDer, reg.total(omtDer), elem.currentWallDistance,
                reg, true, production);

        double[] source = new double[nEqs];
        source[dim + 1] = t.srcK;
        source[dim + 2] = t.srcW;
        // convection of g, the wall distance moves with the mesh
        for (int d = 0; d < dim; d++) {
            source[dim + 2] -= (W[d + 1] - elem.meshVelocity[d]) * reg.dg[d];
        }
        return source;
    }

    /** wall value of omega, Menter: omWallFactor * 6 nu / (beta1 y1^2) */
    protected double wallOmega(ElementData elem) {
        double y1 = elem.elemWallDistance > D_MIN ? elem.elemWallDistance : 1e-6;
        return omWallFactor * 6 / (Re * wallBeta() * y1 * y1);
    }

    @Override
    public double[] boundaryValue(double[] WL, double[] n, int TT, ElementData elem) {
        double[] WR = new double[nEqs];

        switch (TT) {
            case (BoundaryType.WALL): {
                double[] u = elem.meshVelocity;
                WR[0] = WL[0];
                for (int d = 0; d < dim; d++) {
                    WR[d + 1] = u[d];
                }
                WR[dim + 1] = 0;
                WR[dim + 2] = regularized ? 0 : Math.log(wallOmega(elem));
                break;
            }
            case (BoundaryType.INVISCID_WALL): {
                WR = Arrays.copyOf(WL, nEqs);
                double un = 0;
                for (int d = 0; d < dim; d++) {
                    un += WL[d + 1] * n[d];
                }
                for (int d = 0; d < dim; d++) { // tangent to the wall
                    WR[d + 1] = WL[d + 1] - n[d] * un;
                }
                break;
            }
            case (BoundaryType.INLET):
                WR[0] = WL[0];
                for (int d = 0; d < dim; ++d) {
                    WR[d + 1] = VIn[d];
                }
                WR[dim + 1] = kIn;
                WR[dim + 2] = Math.log(omIn) - new Regularisation(elem).g;
                break;

            case (BoundaryType.OUTLET):
                WR = Arrays.copyOf(WL, nEqs);
                WR[0] = pOut;
                break;

            default:
                WR = Arrays.copyOf(WL, nEqs);
        }
        return WR;
    }

    @Override
    public double pressure(double[] W) {
        return W[0];
    }

    @Override
    public double[] stressVector(double[] W, double[] dW, double[] normal) {
        double[] J = velocityJacobian(dW);
        double[] stressVector = new double[dim];
        for (int d = 0; d < dim; ++d) {
            stressVector[d] -= W[0] * normal[d];
            for (int f = 0; f < dim; ++f) {
                stressVector[d] += 1 / Re * (J[dim * d + f] + J[dim * f + d]) * normal[f];
            }
        }
        return stressVector;
    }

    @Override
    public double maxEigenvalue(double[] W, ElementData elem) {
        double u = 0;
        for (int d = 0; d < dim; d++) {
            u += W[d + 1] * W[d + 1];
        }
        return Math.sqrt(u);
    }

    @Override
    public double[] convectiveFluxJacobian(double[] W, double[] n, ElementData elemData) {
        throw new UnsupportedOperationException("operation not supported");
    }

    @Override
    public double[] diffusiveFluxJacobian(double[] W, double[] dW, double n[], ElementData elemData) {
        throw new UnsupportedOperationException("operation not supported");
    }

    @Override
    public double[] sourceTermJacobian(double[] W, double[] dW, ElementData elemData) {
        throw new UnsupportedOperationException("operation not supported");
    }

    @Override
    public boolean isIPFace(int TT) {
        return TT == BoundaryType.WALL;
    }

    @Override
    public double[] combineShockSensors(double[] shock) {
        // the mean flow equations use the sensor of the pressure, k and w~
        // keep their own sensors (artificial viscosity on the turbulence
        // equations only: dampInnerCoef = 0, 0, 0, c, c)
        for (int m = 1; m <= dim; m++) {
            shock[m] = shock[0];
        }
        return shock;
    }

    @Override
    public void saveReferenceValues(String filePath) throws IOException {
        FlowProProperties output = new FlowProProperties();
        output.setProperty("l", Double.toString(lRef));
        output.setProperty("v", Double.toString(velocityRef));
        output.setProperty("t", Double.toString(tRef));
        output.setProperty("rho", Double.toString(rho));
        output.setProperty("p", Double.toString(pRef));
        output.store(new FileOutputStream(filePath), null);
    }

    @Override
    public double[] getReferenceValues() {
        return new double[]{lRef, pRef, rho, velocityRef, tRef};
    }

    @Override
    public double[] getResults(double[] W, double[] dW, double[] X, String name, ElementData elemData) {
        if (regularized && (name.equals("omega") || name.equals("mut") || name.equals("turbulentviscosity"))) {
            if (!(elemData.elemWallDistance > 0)) {
                throw new UnsupportedOperationException("quantity \"" + name
                        + "\" of omegaForm = regularized needs the wall distance (file wallDistance.txt)");
            }
            double omega = Math.exp(W[dim + 2] + new Regularisation(elemData).g);
            return new double[]{name.equals("omega") ? velocityRef / lRef * omega
                : Math.max(W[dim + 1], 0) / omega * Re};
        }
        return getResults(W, dW, X, name);
    }

    @Override
    public double[] getResults(double[] W, double[] dW, double[] X, String name) {
        switch (name) {
            case "pressure":
                return new double[]{pRef * W[0]};

            case "xVelocity":
                return new double[]{velocityRef * W[1]};

            case "yVelocity":
                if (dim > 1) {
                    return new double[]{velocityRef * W[2]};
                }
                throw new UnsupportedOperationException("undefined value " + name);

            case "zVelocity":
                if (dim > 2) {
                    return new double[]{velocityRef * W[3]};
                }
                throw new UnsupportedOperationException("undefined value " + name);

            case "velocity":
                double[] velocity = new double[dim];
                for (int i = 0; i < dim; i++) {
                    velocity[i] = velocityRef * W[i + 1];
                }
                return velocity;

            case "div":
                double div = 0;
                for (int i = 0; i < dim; i++) {
                    div += dW[nEqs * i + i + 1];
                }
                return new double[]{velocityRef / lRef * div};

            case "vorticity":
                if (dim == 2) {
                    double dvdx = dW[2];
                    double dudy = dW[nEqs + 1];
                    return new double[]{velocityRef / lRef * (dvdx - dudy)};
                }
                throw new UnsupportedOperationException("quantity \"" + name
                        + "\" is only available in two dimensions");

            case "k":
                return new double[]{velocityRef * velocityRef * W[dim + 1]};

            case "omega":
                return new double[]{velocityRef / lRef * Math.exp(W[dim + 2])};

            case "mut": // nu_t / nu (with the unlimited omega)
            case "turbulentviscosity":
                return new double[]{Math.max(W[dim + 1], 0) / Math.exp(W[dim + 2]) * Re};

            default:
                throw new UnsupportedOperationException("undefined value " + name);
        }
    }
}
