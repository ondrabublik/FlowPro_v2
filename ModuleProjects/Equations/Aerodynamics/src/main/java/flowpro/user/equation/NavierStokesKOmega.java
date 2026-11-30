package flowpro.user.equation;

import flowpro.api.ElementData;
import flowpro.api.FlowProProperties;
import java.io.IOException;
import java.util.Arrays;

/**
 * Compressible RANS equations with a two-equation k-omega turbulence model.
 *
 * Unknowns W = (rho, rho u, E, rho k, rho w~), w~ = ln(omega). The logarithm
 * of omega keeps omega positive and makes its near-wall behaviour (omega ~
 * 1/y^2) representable by polynomials (Bassi et al., Comput. Fluids 34, 2005).
 * The total energy E does not contain k.
 *
 * Variants (parameter variant):
 * <ul>
 * <li>SST (default) - Menter SST-2003 (Menter, Kuntz, Langtry 2003, as in NASA
 * TMR), mu_t = rho a1 k / max(a1 omega, S F2), production limiter 10.</li>
 * <li>Wilcox2006 - Wilcox k-omega 2006 with the stress limiter (Clim = 7/8) and
 * the cross diffusion sigma_d.</li>
 * </ul>
 *
 * Solver units: lengths in lRef, rho and p in the stagnation state, velocity
 * sqrt(pRef/rhoRef), molecular viscosity mu = mu~(T)/Re (mu~ = 1 or
 * Sutherland), k in velocity^2, omega in velocity/length, nu_t = k/omega.
 *
 * Equation for w~: rho Dw~/Dt = 1/omega (equation for omega), i.e. the
 * diffusion flux (mu + sigma_w mu_t) grad w~ and the source
 * P_w/omega - beta rho omega + (mu + sigma_w mu_t) |grad w~|^2 + CD/omega.
 *
 * Wall: k = 0, omega = omWallFactor * 6 nu / (beta1 y1^2) (Menter), y1 = height
 * of the first cell (largest wall distance of the vertices of the element).
 */
public class NavierStokesKOmega extends Aerodynamics {

    protected static final double P_TOL = 1e-1;
    // bounds of w~ = ln(omega) when omega is evaluated, only against overflow:
    // a tight upper bound freezes the destruction -beta rho omega and an
    // overshoot of w~ then grows without limit (driven by |grad w~|^2)
    protected static final double OMT_MIN = -300;
    protected static final double OMT_MAX = 300;
    protected static final double D_MIN = 1e-12;

    protected static final int SST = 0;
    protected static final int WILCOX2006 = 1;
    protected int variant;

    // inlet turbulence (solver units, per unit mass)
    protected double kIn;
    protected double omIn;
    protected double omWallFactor;
    // bounds of the gradient sources of the w~ equation relative to the destruction
    // beta rho omega (0 = off): (mu + sigma_w mu_t)|grad w~|^2 and the cross diffusion CD/omega
    protected double gradOmegaLimit;
    protected double crossDiffusionLimit;

    // viscosity law: Sutherland when SuthConst is given, otherwise constant
    protected boolean isSutherland;
    protected double suthT; // Sutherland constant / stagnation temperature

    protected double Prt;

    // SST constants (set 1 inner, set 2 outer)
    protected double a1 = 0.31, betaStar = 0.09, kappaK = 0.41;
    protected double sk1 = 0.85, sw1 = 0.5, beta1 = 0.075;
    protected double sk2 = 1.0, sw2 = 0.856, beta2 = 0.0828;
    protected double gamma1, gamma2;
    protected double prodLimit = 10;

    // Wilcox 2006 constants
    protected double wAlpha = 13.0 / 25, wBeta0 = 0.0708, wSk = 0.6, wSw = 0.5, wSd = 1.0 / 8, wClim = 7.0 / 8;

    @Override
    public void init(FlowProProperties props) throws IOException {
        int dimension = props.getInt("dimension");
        super.init(props, dimension, dimension + 4, true);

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

        // optional change of the model constants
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
        Prt = getOpt(props, "Prt", 0.9);
        omWallFactor = getOpt(props, "omWallFactor", 10);
        gradOmegaLimit = getOpt(props, "gradOmegaLimit", 1);
        crossDiffusionLimit = getOpt(props, "crossDiffusionLimit", 0);

        isSutherland = props.containsKey("SuthConst");
        if (isSutherland) {
            double TRef = pRef / (rhoRef * cv * (kapa - 1)); // stagnation temperature
            suthT = props.getDouble("SuthConst") / TRef;
        }

        // free stream state (solver units)
        double[] W = farField();
        double rhoInf = W[0];
        double uInf2 = 0;
        for (int d = 0; d < dim; ++d) {
            uInf2 += W[d + 1] * W[d + 1] / (rhoInf * rhoInf);
        }
        double pInf = (kapa - 1) * (W[dim + 1] - 0.5 * rhoInf * uInf2);
        double muInf = viscosity(rhoInf, pInf) / Re;

        // inlet turbulence: either Tu [%] and mu_t/mu, or k and omega directly
        if (props.containsKey("tuIn")) {
            double tu = props.getDouble("tuIn") / 100;
            double ratio = props.getDouble("mutRatioIn");
            kIn = 1.5 * tu * tu * uInf2;
            omIn = rhoInf * kIn / (ratio * muInf);
        } else {
            kIn = props.getDouble("kIn");
            omIn = props.getDouble("omIn");
        }
        if (isInletSupersonic) {
            WIn[dimension + 2] = WIn[0] * kIn;
            WIn[dimension + 3] = WIn[0] * Math.log(omIn);
        }
        System.out.printf("k-omega %s: kIn = %.4e, omIn = %.4e, mu_t/mu = %.3e (solver units)%n",
                variant == SST ? "SST-2003" : "Wilcox 2006", kIn, omIn, rhoInf * kIn / omIn / muInf);
    }

    static double getOpt(FlowProProperties props, String key, double def) throws IOException {
        return props.containsKey(key) ? props.getDouble(key) : def;
    }

    /**
     * Dimensionless molecular viscosity mu~(T) (1 at the stagnation
     * temperature), the solver viscosity is mu~/Re.
     */
    protected double viscosity(double rho, double p) {
        if (!isSutherland) {
            return 1;
        }
        double T = p / rho;
        return Math.pow(T, 1.5) * (1 + suthT) / (T + suthT);
    }

    @Override
    public double pressure(double[] W) {
        W[0] = limiteRho(W[0]);

        double momentum2 = .0;
        for (int d = 0; d < dim; ++d) {
            momentum2 += W[d + 1] * W[d + 1];
        }

        double p = (kapa - 1) * (W[dim + 1] - momentum2 / (2 * W[0]));
        if (p < P_TOL) {
            p = P_TOL * Math.exp((p - P_TOL) / P_TOL);
        }
        return p;
    }

    /** free stream state without the turbulence variables */
    protected double[] farField() {
        double[] W = new double[nEqs];
        if (isInletSupersonic) {
            System.arraycopy(WIn, 0, W, 0, dim + 2);
            return W;
        }
        double machIn = Math.sqrt(2 / (kapa - 1) * (Math.pow((1 / pOut), (kapa - 1) / kapa) - 1));
        double rhoIn = Math.pow(1 + ((kapa - 1) / 2) * machIn * machIn, 1 / (1 - kapa));
        double VIn = machIn * Math.sqrt((kapa * pOut) / rhoIn);

        double[] vIn = new double[dim];
        double alpha = 0;
        double beta = 0;
        if (attackAngle != null) {
            alpha = attackAngle[0];
            if (dim == 3) {
                beta = attackAngle[1];
            }
        }
        switch (dim) {
            case 1:
                vIn[0] = VIn;
                break;
            case 2:
                vIn[0] = VIn * Math.cos(alpha);
                vIn[1] = VIn * Math.sin(alpha);
                break;
            case 3:
                vIn[0] = VIn * Math.cos(alpha) * Math.cos(beta);
                vIn[1] = VIn * Math.sin(alpha) * Math.cos(beta);
                vIn[2] = VIn * Math.sin(beta);
        }
        W[0] = rhoIn;
        for (int d = 0; d < dim; ++d) {
            W[d + 1] = rhoIn * vIn[d];
        }
        W[dim + 1] = pOut / (kapa - 1) + 0.5 * rhoIn * VIn * VIn;
        return W;
    }

    @Override
    public double[] constInitCondition() {
        if (isInletSupersonic) {
            return WIn;
        }
        double[] W = farField();
        W[dim + 2] = W[0] * kIn;
        W[dim + 3] = W[0] * Math.log(omIn);
        return W;
    }

    @Override
    public double[] numericalConvectiveFlux(double WL[], double WR[], double[] n, int TT, ElementData elem) {
        WL[0] = limiteRho(WL[0]);
        WR[0] = limiteRho(WR[0]);

        double[] f = new double[nEqs];

        switch (TT) {
            case (BoundaryType.WALL):
            case (BoundaryType.INVISCID_WALL):
                double p = pressure(WR);
                double V = .0;
                for (int d = 0; d < dim; ++d) {
                    f[d + 1] = p * n[d];
                    V += elem.meshVelocity[d] * n[d];
                }
                f[dim + 1] = p * V;
                // ALE
                for (int j = 0; j < nEqs; j++) {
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
                for (int j = 0; j < nEqs; j++) {
                    f[j] = (fL[j] + fR[j] - maxEigenValue * (WR[j] - WL[j])) / 2;
                }
                break;
        }
        return f;
    }

    @Override
    public double[] convectiveFlux(double[] W, double[] n, ElementData elem) {
        W[0] = limiteRho(W[0]);

        double[] f = new double[nEqs];

        double V = .0;
        for (int d = 0; d < dim; ++d) {
            V += W[d + 1] * n[d];
        }
        V /= W[0];

        double p = pressure(W);
        f[0] = W[0] * V;
        for (int d = 0; d < dim; ++d) {
            f[d + 1] = W[d + 1] * V + p * n[d];
        }
        f[dim + 1] = (W[dim + 1] + p) * V;
        f[dim + 2] = W[dim + 2] * V;
        f[dim + 3] = W[dim + 3] * V;
        return f;
    }

    @Override
    public double[] boundaryValue(double[] WL, double[] n, int TT, ElementData elem) {
        WL[0] = limiteRho(WL[0]);
        double[] WR = new double[nEqs];
        double p = pressure(WL);

        switch (TT) {
            case (BoundaryType.WALL): {
                double[] u = elem.meshVelocity;
                double absVelocity2 = .0;
                for (int d = 0; d < dim; ++d) {
                    absVelocity2 += u[d] * u[d];
                }
                WR[0] = WL[0];
                for (int d = 0; d < dim; ++d) {
                    WR[d + 1] = WR[0] * u[d];
                }
                WR[dim + 1] = p / (kapa - 1) + WR[0] * absVelocity2 / 2;
                WR[dim + 2] = 0;
                WR[dim + 3] = WR[0] * Math.log(wallOmega(WL[0], p, elem));
                break;
            }
            case (BoundaryType.INVISCID_WALL):
                WR = Arrays.copyOf(WL, nEqs);
                break;

            case (BoundaryType.INLET):
                if (!isInletSupersonic) { // subsonic inlet
                    double mach;
                    if (p > pIn0) {
                        mach = 0;
                    } else {
                        mach = Math.sqrt((2 / (kapa - 1)) * (-1 + Math.pow(pIn0 / p, (kapa - 1) / kapa)));
                    }
                    double rhoIn = rhoIn0 * Math.pow((1 + ((kapa - 1) / 2) * mach * mach), 1 / (1 - kapa));
                    double inletVelocity = mach * Math.sqrt((kapa * p) / rhoIn);
                    double E = p / (kapa - 1) + 0.5 * rhoIn * inletVelocity * inletVelocity;

                    WR[0] = rhoIn;
                    if (attackAngle == null) {
                        for (int d = 0; d < dim; ++d) {
                            WR[d + 1] = -rhoIn * inletVelocity * n[d];
                        }
                    } else {
                        double[] dir;
                        if (dim == 2) {
                            dir = new double[]{Math.cos(attackAngle[0]), Math.sin(attackAngle[0])};
                        } else {
                            dir = new double[]{Math.cos(attackAngle[0]) * Math.cos(attackAngle[1]), Math.sin(attackAngle[0]) * Math.cos(attackAngle[1]), Math.sin(attackAngle[1])};
                        }
                        for (int d = 0; d < dim; ++d) {
                            WR[d + 1] = rhoIn * inletVelocity * dir[d];
                        }
                    }
                    WR[dim + 1] = E;
                    WR[dim + 2] = rhoIn * kIn;
                    WR[dim + 3] = rhoIn * Math.log(omIn);
                } else { // supersonic inlet
                    WR = Arrays.copyOf(WIn, nEqs);
                }
                break;

            case (BoundaryType.OUTLET):
                double rhoOut = WL[0];
                double absVelocity2 = .0;
                for (int d = 0; d < dim; ++d) {
                    absVelocity2 += WL[d + 1] * WL[d + 1];
                }
                absVelocity2 /= rhoOut * rhoOut;

                double a = Math.sqrt(kapa * p / WL[0]);
                double mach = Math.sqrt(absVelocity2) / a;

                if (mach < 1) {  // subsonic outlet
                    WR = Arrays.copyOf(WL, nEqs);
                    WR[dim + 1] = pOut / (kapa - 1) + rhoOut * absVelocity2 / 2;
                } else {  // supersonic outlet
                    WR = Arrays.copyOf(WL, nEqs);
                }
                break;

            default:
                WR = Arrays.copyOf(WL, nEqs);
        }
        return WR;
    }

    /**
     * Wall value of omega, Menter: omWallFactor * 6 nu / (beta1 y1^2), y1 =
     * height of the first cell.
     */
    protected double wallOmega(double rho, double p, ElementData elem) {
        double y1 = elem.elemWallDistance > D_MIN ? elem.elemWallDistance : 1e-6;
        double nu = viscosity(rho, p) / (Re * rho);
        double beta = variant == SST ? beta1 : wBeta0;
        return omWallFactor * 6 * nu / (beta * y1 * y1);
    }

    /** turbulence quantities at one point */
    protected static class Turb {

        double mut;   // eddy viscosity (momentum, heat)
        double diffK; // diffusion coefficient of k, mu + sigma_k mu_t
        double diffW; // diffusion coefficient of w~
        double srcK;
        double srcW;
        double F1;
    }

    /**
     * k-omega closure.
     *
     * @param rho density
     * @param mu molecular viscosity (solver units, incl. 1/Re)
     * @param k turbulent kinetic energy (may be negative, DG undershoot)
     * @param omt w~ = ln(omega)
     * @param J velocity gradient, J[dim*i + j] = du_i/dx_j
     * @param kDer grad k
     * @param omtDer grad w~
     * @param D wall distance
     * @param withSource evaluate the source terms
     */
    protected Turb closure(double rho, double mu, double k, double omt, double[] J, double[] kDer, double[] omtDer,
            double D, boolean withSource) {
        Turb t = new Turb();
        double kb = Math.max(k, 0);
        double nu = mu / rho;
        D = Math.max(Math.abs(D), D_MIN);

        // strain rate: S2 = 2 S:S - 2/3 div^2 (= 2 S*:S*), SS = 2 S:S
        double div = 0;
        double SS = 0;
        for (int i = 0; i < dim; i++) {
            div += J[dim * i + i];
            for (int j = 0; j < dim; j++) {
                double s = 0.5 * (J[dim * i + j] + J[dim * j + i]);
                SS += 2 * s * s;
            }
        }
        double S2 = Math.max(SS - 2.0 / 3 * div * div, 0);

        // realizable omega (Bassi et al. 2005): the Reynolds stress
        // 2/3 rho k I - 2 mu_t S* is positive semidefinite for
        // omega >= 3 lambda_max(S*). Without this bound the production
        // gamma S^2/omega of the w~ equation grows exponentially for an
        // undershoot of w~ and the Newton iterations oscillate.
        double om = Math.max(Math.exp(Math.min(Math.max(omt, OMT_MIN), OMT_MAX)),
                3 * maxEigenvalueStrain(J, div, S2));
        double kw = 0;   // grad k . grad w~
        double ww = 0;   // |grad w~|^2
        for (int d = 0; d < dim; d++) {
            kw += kDer[d] * omtDer[d];
            ww += omtDer[d] * omtDer[d];
        }

        if (variant == SST) {
            double sk = Math.sqrt(kb);
            double arg2 = Math.max(2 * sk / (betaStar * om * D), 500 * nu / (D * D * om));
            double F2 = Math.tanh(arg2 * arg2);
            double omT = Math.max(om, Math.sqrt(SS) * F2 / a1);
            t.mut = rho * kb / omT;

            double CD = Math.max(2 * rho * sw2 * kw, 1e-20);
            double arg1 = Math.min(Math.max(sk / (betaStar * om * D), 500 * nu / (D * D * om)),
                    4 * rho * sw2 * kb / (CD * D * D));
            double F1 = Math.tanh(arg1 * arg1 * arg1 * arg1);
            t.F1 = F1;
            double sigK = F1 * sk1 + (1 - F1) * sk2;
            double sigW = F1 * sw1 + (1 - F1) * sw2;
            t.diffK = mu + sigK * t.mut;
            t.diffW = mu + sigW * t.mut;

            if (withSource) {
                double beta = F1 * beta1 + (1 - F1) * beta2;
                double gam = F1 * gamma1 + (1 - F1) * gamma2;
                double P = t.mut * S2 - 2.0 / 3 * rho * kb * div;
                double Pk = Math.min(P, prodLimit * betaStar * rho * om * kb);
                t.srcK = Pk - betaStar * rho * om * kb;
                // gamma rho / mu_t P / omega, mu_t = rho k / omT
                t.srcW = gam * rho * (S2 - 2.0 / 3 * omT * div) / om
                        - beta * rho * om
                        + gradOmegaSource(t.diffW * ww, beta * rho * om)
                        + crossDiffusionSource(2 * (1 - F1) * rho * sw2 * kw / om, beta * rho * om);
            }
        } else { // Wilcox 2006
            double omT = Math.max(om, wClim * Math.sqrt(S2 / betaStar));
            t.mut = rho * kb / omT;
            double mutD = rho * kb / om; // diffusion uses the unlimited omega
            t.diffK = mu + wSk * mutD;
            t.diffW = mu + wSw * mutD;
            t.F1 = 1;

            if (withSource) {
                double fBeta = 1;
                if (dim == 3) {
                    // chi_w = |W_ij W_jk S^_ki / (beta* omega)^3|, S^ = S - div/2 I
                    double chi = 0;
                    for (int i = 0; i < 3; i++) {
                        for (int j = 0; j < 3; j++) {
                            double Wij = 0.5 * (J[3 * i + j] - J[3 * j + i]);
                            for (int l = 0; l < 3; l++) {
                                double Wjl = 0.5 * (J[3 * j + l] - J[3 * l + j]);
                                double Sli = 0.5 * (J[3 * l + i] + J[3 * i + l]) - (l == i ? 0.5 * div : 0);
                                chi += Wij * Wjl * Sli;
                            }
                        }
                    }
                    chi = Math.abs(chi / Math.pow(betaStar * om, 3));
                    fBeta = (1 + 85 * chi) / (1 + 100 * chi);
                }
                double P = t.mut * S2 - 2.0 / 3 * rho * kb * div;
                double sd = kw > 0 ? wSd : 0;
                t.srcK = P - betaStar * rho * om * kb;
                // alpha omega/k P / omega
                t.srcW = wAlpha * rho * (S2 / omT - 2.0 / 3 * div)
                        - wBeta0 * fBeta * rho * om
                        + gradOmegaSource(t.diffW * ww, wBeta0 * fBeta * rho * om)
                        + crossDiffusionSource(sd * rho * kw / om, wBeta0 * fBeta * rho * om);
            }
        }
        return t;
    }

    /**
     * Largest eigenvalue of the traceless strain rate S* = S - div/3 I (in 2D
     * with the component S*_zz = -div/3; in 3D the bound sqrt(S2/3)).
     */
    protected double maxEigenvalueStrain(double[] J, double div, double S2) {
        if (dim == 2) {
            double a = J[0] - div / 3;
            double b = J[3] - div / 3;
            double c = 0.5 * (J[1] + J[2]);
            double lam = 0.5 * (a + b) + Math.sqrt(0.25 * (a - b) * (a - b) + c * c);
            return Math.max(lam, -div / 3);
        }
        return Math.sqrt(S2 / 3);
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

    /** velocity gradient J[dim*i + j] = du_i/dx_j from the conservative variables */
    protected double[] velocityJacobian(double[] W, double[] dW) {
        double rho = W[0];
        double[] J = new double[dim * dim];
        for (int d = 0; d < dim; ++d) {
            double u = W[d + 1] / rho;
            for (int f = 0; f < dim; ++f) {
                J[dim * d + f] = (dW[f * nEqs + d + 1] - dW[f * nEqs] * u) / rho;
            }
        }
        return J;
    }

    /** gradient of the specific quantity W[m]/rho */
    protected double[] specificGradient(double[] W, double[] dW, int m) {
        double rho = W[0];
        double q = W[m] / rho;
        double[] g = new double[dim];
        for (int d = 0; d < dim; ++d) {
            g[d] = (dW[d * nEqs + m] - dW[d * nEqs] * q) / rho;
        }
        return g;
    }

    @Override
    public double[] diffusiveFlux(double[] W, double[] dW, double[] n, ElementData elem) {
        W[0] = limiteRho(W[0]);
        double rho = W[0];

        double[] velocity = new double[dim];
        double velocity2 = .0;
        for (int d = 0; d < dim; ++d) {
            velocity[d] = W[d + 1] / rho;
            velocity2 += velocity[d] * velocity[d];
        }
        double[] J = velocityJacobian(W, dW);

        double p = pressure(W);
        double[] pOverRhoDer = new double[dim];
        for (int d = 0; d < dim; ++d) {
            double temp = .0;
            for (int f = 0; f < dim; ++f) {
                temp += velocity[f] * J[dim * f + d];
            }
            double pDer = (kapa - 1) * (dW[d * nEqs + dim + 1] - dW[d * nEqs] * velocity2 / 2 - rho * temp);
            pOverRhoDer[d] = (rho * pDer - p * dW[d * nEqs]) / (rho * rho);
        }

        // stress tensor 2 S - 2/3 div I
        double[] stress = new double[dim * dim];
        double trace = .0;
        for (int d = 0; d < dim; ++d) {
            trace += J[dim * d + d];
            for (int f = 0; f < dim; ++f) {
                stress[dim * d + f] = J[dim * d + f] + J[dim * f + d];
            }
        }
        for (int d = 0; d < dim; ++d) {
            stress[dim * d + d] -= 2.0 / 3 * trace;
        }

        double k = W[dim + 2] / rho;
        double omt = W[dim + 3] / rho;
        double[] kDer = specificGradient(W, dW, dim + 2);
        double[] omtDer = specificGradient(W, dW, dim + 3);

        double mu = viscosity(rho, p) / Re;
        Turb t = closure(rho, mu, k, omt, J, kDer, omtDer, elem.currentWallDistance, false);
        double muEff = mu + t.mut;
        double kIso = 2.0 / 3 * rho * Math.max(k, 0);

        double heat = kapa / (kapa - 1) * (mu / Pr + t.mut / Prt);
        double[] flux = new double[nEqs];
        for (int d = 0; d < dim; ++d) {
            double tmp = .0;
            for (int f = 0; f < dim; ++f) {
                double tau = muEff * stress[dim * d + f] - (d == f ? kIso : 0);
                flux[f + 1] += tau * n[d];
                tmp += velocity[f] * tau;
            }
            flux[dim + 1] += (tmp + heat * pOverRhoDer[d]) * n[d];
            flux[dim + 2] += t.diffK * kDer[d] * n[d];
            flux[dim + 3] += t.diffW * omtDer[d] * n[d];
        }
        return flux;
    }

    @Override
    public double[] numericalDiffusiveFlux(double Wc[], double dWc[], double[] n, int TT, ElementData elem) {
        Wc[0] = limiteRho(Wc[0]);

        double[] flux = diffusiveFlux(Wc, dWc, n, elem);
        if (TT < 0) {
            if (TT == BoundaryType.WALL) {
                // adiabatic wall: no heat flux, only the work of the viscous
                // stress of a moving wall u_wall . (tau n)
                double work = .0;
                for (int d = 0; d < dim; ++d) {
                    work += elem.meshVelocity[d] * flux[d + 1];
                }
                flux[dim + 1] = work;
            } else {
                Arrays.fill(flux, .0);
            }
        }
        return flux;
    }

    @Override
    public boolean isSourcePresent() {
        return true;
    }

    @Override
    public double[] sourceTerm(double[] W, double[] dW, ElementData elem) {
        W[0] = limiteRho(W[0]);
        double rho = W[0];
        double p = pressure(W);
        double[] J = velocityJacobian(W, dW);
        double k = W[dim + 2] / rho;
        double omt = W[dim + 3] / rho;
        double[] kDer = specificGradient(W, dW, dim + 2);
        double[] omtDer = specificGradient(W, dW, dim + 3);

        double mu = viscosity(rho, p) / Re;
        Turb t = closure(rho, mu, k, omt, J, kDer, omtDer, elem.currentWallDistance, true);

        double[] source = new double[nEqs];
        source[dim + 2] = t.srcK;
        source[dim + 3] = t.srcW;
        return source;
    }

    @Override
    public double[] getResults(double[] W, double[] dW, double[] X, String name) {
        double rho = W[0];
        switch (name.toLowerCase()) {
            case "temperature":
                double velocity2 = 0;
                for (int i = 0; i < dim; i++) {
                    velocity2 += (W[i + 1] / rho) * (W[i + 1] / rho);
                }
                return new double[]{velocityRef * velocityRef * (W[dim + 1] / rho - velocity2 / 2) / cv};

            case "energy":
                return new double[]{pRef * W[dim + 1]};

            case "k":
                return new double[]{velocityRef * velocityRef * W[dim + 2] / rho};

            case "omega":
                return new double[]{velocityRef / lRef * Math.exp(W[dim + 3] / rho)};

            case "mut": // mu_t / mu (with the unlimited omega)
            case "turbulentviscosity": {
                double mu = viscosity(rho, pressure(W)) / Re;
                return new double[]{rho * Math.max(W[dim + 2] / rho, 0) / Math.exp(W[dim + 3] / rho) / mu};
            }

            default:
                return super.getResults(W, dW, X, name);
        }
    }

    /**
     * The mean flow equations use the sensor of the density (as Aerodynamics),
     * rho k and rho w~ keep their own sensors, so that the artificial
     * viscosity can act on the turbulence equations only
     * (dampInnerTol = 1, dampInnerCoef = 0, 0, 0, 0, c, c).
     */
    @Override
    public double[] combineShockSensors(double[] shock) {
        for (int m = 1; m <= dim + 1; m++) {
            shock[m] = shock[0];
        }
        return shock;
    }

    @Override
    public double[] stressVector(double[] W, double[] dW, double[] normal) {
        double rho = W[0];
        double[] J = velocityJacobian(W, dW);
        double[] stress = new double[dim * dim];
        double trace = .0;
        for (int d = 0; d < dim; ++d) {
            trace += J[dim * d + d];
            for (int f = 0; f < dim; ++f) {
                stress[dim * d + f] = J[dim * d + f] + J[dim * f + d];
            }
        }
        for (int d = 0; d < dim; ++d) {
            stress[dim * d + d] -= 2.0 / 3 * trace;
        }

        double p = pressure(W);
        double mu = viscosity(rho, p) / Re; // mu_t = 0 at the wall
        double[] normalStress = new double[dim];
        for (int d = 0; d < dim; ++d) {
            normalStress[d] -= p * normal[d];
            for (int f = 0; f < dim; ++f) {
                normalStress[d] += mu * stress[dim * d + f] * normal[f];
            }
        }
        return normalStress;
    }
}
