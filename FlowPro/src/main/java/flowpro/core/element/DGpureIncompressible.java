/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package flowpro.core.element;

import flowpro.api.FlowProProperties;
import flowpro.api.Mat;
import flowpro.core.Mesh;
import flowpro.core.curvedBoundary.FaceCurvature;
import flowpro.core.elementType.ElementType;
import java.io.IOException;
import java.util.Arrays;

/**
 *
 * @author obublik
 */
public class DGpureIncompressible extends Element {

    public double penalty;    // interior penalty constant
    public double beta0;  // direct discontinuous constant 

    // order 1: viscous flux from the jump and Green-Gauss gradient in the source term
    private boolean p0Gradient;
    // p0Gradient in the elements at the wall: turbulent production from the momentum fluxes
    private boolean p0Production;
    // p0Gradient: derivative of the source integral [m] with respect to the gradient
    // [nEqs * d + j] and to the production [dim * nEqs] (only if wallProduction),
    // computed in prepareResiduum and read by the neighbours
    private volatile double[][] sourceDerivative;

    // artificial damping
    public double dampTol;   // tolerance pro pridavnou viskozitu
    public double dampInnerTol; // tolerance pro pridavnou viskozitu uvnitr
    public double[] dampInnerCoef; // koeficienty pro pridavnou viskozitu uvnitr
    public double dampConst; // konstantni pridavna viskozita 
    
    public DGpureIncompressible(){
        
    }
    
    public void set(int index, double[][] vertices, double[][] Uinit, double[] wallDistance, double[][] externalField, int[] TT, int[] TP, int[] TEale, int[] TEshift, double[][] shift, FaceCurvature fCurv, double[][] blendFun, double[] initW,
            Mesh mesh, ElementType elemType) throws IOException {
        super.set(index, vertices, Uinit, wallDistance, externalField, TT, TP, TEale, TEshift, shift, fCurv, blendFun, initW, mesh, elemType);
    }

    public void initMethod(FlowProProperties props) throws IOException {
        computeOrderTruncationMatrix();
        
        // damping
        dampTol = props.getDouble("dampTol");
        dampConst = props.getDouble("dampConst");

        // iterative solver setting
        if (props.containsKey("dampInnerTol")) {
            dampInnerTol = props.getDouble("dampInnerTol");
        } else {
            dampInnerTol = 0;
        }
        if (props.containsKey("dampInnerCoef")) {
            dampInnerCoef = props.getDoubleArray("dampInnerCoef");
        } else {
            dampInnerCoef = null;
        }

        if (props.containsKey("penalty")) {
            penalty = props.getDouble("penalty");
        } else {
            penalty = 0;
        }
        penaltyCoef = readPenaltyCoef(props);
        p0Gradient = props.containsKey("p0Gradient") && props.getBoolean("p0Gradient");
        p0Production = props.containsKey("p0Production") && props.getBoolean("p0Production");
        if (p0Production && !p0Gradient) {
            throw new IOException("p0Production needs p0Gradient = true");
        }

        if (props.containsKey("beta0")) {
            beta0 = props.getDouble("beta0");
        } else {
            beta0 = 2;
        }
    }

    public void initCondition() {
        // fill the solution vector with initial condition
        W = new double[nBasis * nEqs];
        Wo = new double[nBasis * nEqs];
        Wo2 = new double[nBasis * nEqs];
        if (initW.length == nBasis * nEqs) {
            System.arraycopy(initW, 0, W, 0, nBasis * nEqs);
            System.arraycopy(initW, 0, Wo, 0, nBasis * nEqs);
            System.arraycopy(initW, 0, Wo2, 0, nBasis * nEqs);
        } else {
            switch (basis.basisType) {
                case "lagrange":
                    for (int i = 0; i < nBasis; i++) {
                        for (int j = 0; j < nEqs; j++) {
                            W[j * nBasis + i] = initW[j];
                            Wo[j * nBasis + i] = initW[j];
                            Wo2[j * nBasis + i] = initW[j];
                        }
                    }
                    break;
                case "orthogonal":
                case "taylor":
                    for (int j = 0; j < nEqs; j++) {
                        W[j * nBasis] = initW[j];
                        Wo[j * nBasis] = initW[j];
                        Wo2[j * nBasis] = initW[j];
                    }
                    break;
            }
        }
    }

    // tato funkce vypocitava reziduum__________________________________________
    @Override
    public void residuum(double[] V, double[] K, double[][] KR) {

        // vypocet toku hranici
        for (int k = 0; k < nFaces; k++) { // opakovani pres jednotlive steny
            residuumWall(k, V, K, KR[k]);
            if (p0Gradient && KR[k] != null) {
                addNeighbourSource(k, V, KR[k]);
            }
        }

        // the volume fluxes vanish for piecewise constant elements (order 1), but the
        // source term does not (it used to be skipped together with them)
        boolean volumeFluxes = elemType.order > 1;
        if (volumeFluxes || eqn.isSourcePresent()) {
            double[] nor = new double[dim];
            double[][] f = null;
            double[][] fv = null;
            double[] product = null;
            // before the loop, it fills elemData
            double[] gradient = p0Gradient && !volumeFluxes ? greenGaussGradient(V) : null;
            double production = wallProduction() ? momentumProduction(V) : Double.NaN;

            for (int p = 0; p < Int.nIntVolume; p++) {
                double[] base = Int.basisVolume[p];
                double[][] dBase = Int.dXbasisVolume[p];
                double Jac = Int.JacobianVolume[p];
                double weight = Int.weightsVolume[p];

                // interpolation of mesh velocity, and other data
                double[] u = interpolateVelocityAndFillElementDataObjectOnVolume(Int.interpolantVolume[p]);

                double[] WInt = new double[nEqs];
                double[] dWInt = new double[dim * nEqs];
                for (int m = 0; m < nEqs; m++) {
                    for (int j = 0; j < nBasis; j++) {
                        WInt[m] += (W[m * nBasis + j] + V[m * nBasis + j]) * base[j];
                        for (int d = 0; d < dim; d++) {
                            dWInt[nEqs * d + m] += (W[m * nBasis + j] + V[m * nBasis + j]) * dBase[j][d];
                        }
                    }
                }
                // convection
                if (volumeFluxes && eqn.isConvective()) {
                    f = new double[dim][];
                    for (int d = 0; d < dim; d++) {
                        nor[d] = 1;
                        f[d] = eqn.convectiveFlux(WInt, nor, elemData);
                        nor[d] = 0;
                    }
                }
                // diffusion
                if (volumeFluxes && eqn.isDiffusive()) {
                    fv = new double[dim][];
                    for (int d = 0; d < dim; d++) {
                        nor[d] = 1;
                        fv[d] = eqn.diffusiveFlux(WInt, dWInt, nor, elemData);
                        nor[d] = 0;
                    }
                }
                // production
                if (eqn.isSourcePresent()) {
                    product = sourceTerm(WInt, gradient != null ? gradient.clone() : dWInt, production);
                }

                for (int m = 0; m < nEqs; m++) {
                    for (int j = 0; j < nBasis; j++) {
                        if (volumeFluxes && eqn.isConvective()) {
                            double fsum = 0;
                            double dWsum = 0;
                            for (int d = 0; d < dim; d++) {
                                if(m > 0){
                                    fsum += (f[d][m] - u[d] * WInt[m]) * dBase[j][d];
                                } else {
                                    fsum += f[d][m] * dBase[j][d];
                                }
                                dWsum += dWInt[nEqs * d + m] * dBase[j][d];
                            }
                            K[nBasis * m + j] += Jac * weight * fsum;
                            if(m > 0){
                                K[nBasis * m + j] -= (eps + dampConst + dampInner[m]) * Jac * weight * dWsum;
                            }
                        }
                        if (volumeFluxes && eqn.isDiffusive() && m > 0) {
                            double fvsum = 0;
                            for (int d = 0; d < dim; d++) {
                                fvsum += fv[d][m] * dBase[j][d];
                            }
                            K[nBasis * m + j] -= Jac * weight * fvsum;
                        }
                        if (eqn.isSourcePresent() && m > 0) {
                            K[nBasis * m + j] += Jac * weight * product[m] * base[j];
                        }
                    }
                }
            }
        }
    }

    /**
     * Green-Gauss gradient of W + V of an element of order 1, the face values are
     * the averages with the neighbours or the boundary values. It is the
     * piecewise constant case of the gradient with the lifted jumps.
     */
    private double[] greenGaussGradient(double[] V) {
        double[] WL = new double[nEqs];
        for (int m = 0; m < nEqs; m++) {
            WL[m] = W[m] + V[m];
        }
        double[] gradient = new double[dim * nEqs];
        for (int k = 0; k < nFaces; k++) {
            double[] WFace;
            if (TT[k] > -1) {
                WFace = elems[TT[k]].calculateAvgW();
                for (int m = 0; m < nEqs; m++) {
                    WFace[m] = (WL[m] + WFace[m]) / 2;
                }
            } else {
                interpolateVelocityAndFillElementDataObjectOnFace(k, Int.faces[k].interpolantFace[0], Int.faces[k].faceIndexes);
                WFace = eqn.boundaryValue(WL, n[k][0], TT[k], elemData);
            }
            for (int m = 0; m < nEqs; m++) {
                for (int d = 0; d < dim; d++) {
                    gradient[nEqs * d + m] += S[k] * WFace[m] * n[k][0][d] / area;
                }
            }
        }
        return gradient;
    }

    /**
     * True if the turbulent production is computed from the momentum fluxes,
     * i.e. in the elements of order 1 at the wall (p0Production). There the
     * gradient contains the jump to the wall. Multiplied by nu_t of the element
     * it gives a production without any counterpart in the momentum equation,
     * because the momentum flux on the wall is only viscous. The other elements
     * use the gradient: the flux of the jumps dissipates also a rigid rotation.
     */
    private boolean wallProduction() {
        if (p0Production && elemType.order == 1 && eqn.isSourcePresent()) {
            for (int k = 0; k < nFaces; k++) {
                if (TT[k] < 0 && eqn.isIPFace(TT[k])) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Turbulent production per unit volume of an element of order 1: the power
     * of the turbulent momentum fluxes of the inner faces on the jumps of the
     * velocity, one half belongs to each of the two elements.
     */
    private double momentumProduction(double[] V) {
        double power = 0;
        for (int k = 0; k < nFaces; k++) {
            if (TT[k] > -1) {
                power += faceProduction(k, V) / 2;
            }
        }
        return power / area;
    }

    // integral of eqn.faceProduction over an inner face (order 1)
    private double faceProduction(int k, double[] V) {
        double beta = par.order == 1 ? 1 : beta0; // as in residuumWall
        double[] WR = elems[TT[k]].calculateAvgW();
        double[] Wc = new double[nEqs];
        double[] jump = new double[nEqs];
        for (int m = 0; m < nEqs; m++) {
            double WL = W[m] + V[m];
            Wc[m] = (WL + WR[m]) / 2;
            jump[m] = WR[m] - WL;
        }
        double integral = 0;
        for (int p = 0; p < Int.faces[k].nIntEdge; p++) {
            double dL = faceDistance(k, p);
            double[] dWc = new double[dim * nEqs];
            for (int m = 0; m < nEqs; m++) {
                for (int d = 0; d < dim; d++) {
                    dWc[nEqs * d + m] = beta * jump[m] / dL * n[k][p][d];
                }
            }
            interpolateVelocityAndFillElementDataObjectOnFace(k, Int.faces[k].interpolantFace[p], Int.faces[k].faceIndexes);
            integral += Int.faces[k].JacobianFace[p] * Int.faces[k].weightsFace[p]
                    * eqn.faceProduction(Wc, dWc, jump, n[k][p], elemData);
        }
        return integral;
    }

    private double[] sourceTerm(double[] WInt, double[] dWInt, double production) {
        return Double.isNaN(production) ? eqn.sourceTerm(WInt, dWInt, elemData)
                : eqn.sourceTerm(WInt, dWInt, production, elemData);
    }

    @Override
    public void prepareResiduum() {
        if (p0Gradient && elemType.order == 1 && insideComputeDomain && eqn.isSourcePresent()) {
            double[] gradient = greenGaussGradient(new double[nEqs]);
            boolean wall = wallProduction();
            double production = wall ? momentumProduction(new double[nEqs]) : Double.NaN;
            double[] source = sourceIntegral(gradient, production);
            double[][] derivative = new double[nEqs][dim * nEqs + (wall ? 1 : 0)];
            if (wall) {
                // the lower bound of the step is against the rounding errors
                double h = 1e-6 * (1e-3 + production);
                double[] perturbed = sourceIntegral(gradient, production + h);
                for (int m = 0; m < nEqs; m++) {
                    derivative[m][dim * nEqs] = (perturbed[m] - source[m]) / h;
                }
            }
            for (int q = 0; q < gradient.length; q++) {
                double value = gradient[q];
                double h = 1e-6 * (1 + Math.abs(value));
                gradient[q] = value + h;
                double[] perturbed = sourceIntegral(gradient, production);
                gradient[q] = value;
                for (int m = 0; m < nEqs; m++) {
                    derivative[m][q] = (perturbed[m] - source[m]) / h;
                }
            }
            sourceDerivative = derivative;
        }
    }

    @Override
    public void releaseResiduum() {
        sourceDerivative = null;
    }

    // integral of the source term of an element of order 1
    private double[] sourceIntegral(double[] gradient, double production) {
        double[] integral = new double[nEqs];
        for (int p = 0; p < Int.nIntVolume; p++) {
            interpolateVelocityAndFillElementDataObjectOnVolume(Int.interpolantVolume[p]);
            double[] product = sourceTerm(W.clone(), gradient.clone(), production);
            for (int m = 0; m < nEqs; m++) {
                integral[m] += Int.JacobianVolume[p] * Int.weightsVolume[p] * product[m];
            }
        }
        return integral;
    }

    /**
     * Linearised change of the source term of the neighbour (order 1), whose
     * gradient and production (wallProduction, only the term of the common
     * face) depend on V of this element, for the Jacobi matrix. KR has the
     * opposite sign than the residuum of the neighbour. It vanishes for V = 0.
     */
    private void addNeighbourSource(int k, double[] V, double[] KR) {
        Element neighbour = elems[TT[k]];
        if (elemType.order > 1 || !(neighbour instanceof DGpureIncompressible)) {
            return;
        }
        double[][] derivative = ((DGpureIncompressible) neighbour).sourceDerivative;
        if (derivative == null) { // neighbour of a higher order or outside of the domain
            return;
        }
        boolean perturbed = false;
        for (double value : V) {
            perturbed |= value != 0;
        }
        if (perturbed && derivative[0].length > dim * nEqs) {
            double change = (faceProduction(k, V) - faceProduction(k, new double[nEqs])) / 2 / neighbour.area;
            for (int m = 1; m < nEqs; m++) {
                KR[m] -= derivative[m][dim * nEqs] * change;
            }
        }
        for (int m = 1; m < nEqs; m++) {
            for (int j = 0; j < nEqs; j++) {
                if (V[j] != 0) {
                    for (int d = 0; d < dim; d++) {
                        // the normal of the neighbour is -n, the face value contains V / 2
                        KR[m] += derivative[m][nEqs * d + j] * S[k] * V[j] / 2 * n[k][0][d] / neighbour.area;
                    }
                }
            }
        }
    }

    // normal distance of the centres of the elements (for a boundary face of the
    // centre of the element and the face)
    private double faceDistance(int k, int p) {
        double dL = 0;
        for (int d = 0; d < dim; d++) {
            if (TT[k] > -1) {
                if (elems[TT[k]].insideComputeDomain) {
                    dL += (Xs[d] - elems[TT[k]].Xs[d]) * n[k][p][d];
                } else {
                    dL += 2 * (Xs[d] - Xes[k][d]) * n[k][p][d];
                }
            } else {
                dL += (Xs[d] - Xes[k][d]) * n[k][p][d];
            }
        }
        return Math.abs(dL);
    }

    // tato funkce vypocitava reziduum__________________________________________
    @Override
    public void residuumWall(int k, double[] V, double[] K, double[] KR) {
        if (KR != null) {
            Arrays.fill(KR, 0.0);
        }
        double[] fn = null;
        double[] fvn = null;
        int[] edgeIndex = Int.faces[k].faceIndexes;

        for (int p = 0; p < Int.faces[k].nIntEdge; p++) { // edge integral
            double[] innerInterpolant = Int.faces[k].interpolantFace[p];
            double[] baseLeft = Int.faces[k].basisFaceLeft[p];
            double[][] dBaseLeft = Int.faces[k].dXbasisFaceLeft[p];
            double Jac = Int.faces[k].JacobianFace[p];
            double weight = Int.faces[k].weightsFace[p];
            double[] baseRight = null;
            double[][] dBaseRight = null;
            if (TT[k] > -1) {
                baseRight = Int.faces[k].basisFaceRight[p];
                dBaseRight = Int.faces[k].dXbasisFaceRight[p];
            }

            double dL = faceDistance(k, p);

            // interpolation of mesh velocity
            double[] u = interpolateVelocityAndFillElementDataObjectOnFace(k, innerInterpolant, edgeIndex);
//            if(TT[k] == -1){
//                  System.out.println(U[edgeIndex[0]][1] + " " + U[edgeIndex[1]][1]);
//            }

            double[] WL = new double[nEqs];
            double[] WR = new double[nEqs];
            double[] dWL = new double[dim * nEqs];
            double[] dWR = new double[dim * nEqs];

            // values from boundary inlet (WL, dWL)
            for (int m = 0; m < nEqs; m++) {
                for (int j = 0; j < nBasis; j++) {
                    WL[m] += (W[m * nBasis + j] + V[m * nBasis + j]) * baseLeft[j];
                    for (int d = 0; d < dim; d++) {
                        dWL[nEqs * d + m] += (W[m * nBasis + j] + V[m * nBasis + j]) * dBaseLeft[j][d];
                    }
                }
            }

            // values from boundary outlet (WR, dWR)
            if (TT[k] > -1) {
                double[] WRp = elems[TT[k]].W;
                for (int m = 0; m < nEqs; m++) {
                    int nRBasis = elems[TT[k]].nBasis;
                    for (int j = 0; j < nRBasis; j++) {
                        WR[m] += WRp[m * nRBasis + j] * baseRight[j];
                        for (int d = 0; d < dim; d++) {
                            dWR[nEqs * d + m] += WRp[m * nRBasis + j] * dBaseRight[j][d];
                        }
                    }
                }
            } else {
                WR = eqn.boundaryValue(WL, n[k][p], TT[k], elemData);
                System.arraycopy(dWL, 0, dWR, 0, dim * nEqs);
            }

            // inviscid flux in integration point
            double vn = 0;
            double[] Wale = new double[nEqs];
            if (eqn.isConvective()) {
                for (int d = 0; d < dim; d++) {
                    vn = vn + u[d] * n[k][p][d];
                }
                if (TT[k] > -1) {
                    for (int j = 0; j < nEqs; j++) {
                        Wale[j] = (WL[j] + WR[j]) / 2;
                    }
                } else {
                    System.arraycopy(WR, 0, Wale, 0, nEqs);
                }
                fn = eqn.numericalConvectiveFlux(WL, WR, n[k][p], TT[k], elemData);	// nevazky tok
            }

            // viscid flux in integration point
            // DDG
            if (eqn.isDiffusive()) {
                // DDG
                if (par.order == 1) {
                    // the gradients vanish, the consistent two-point flux has beta0 = 1
                    beta0 = p0Gradient ? 1 : 0;
                }
                double[] Wc = new double[nEqs];
                double[] dWc = new double[nEqs * dim];
                for (int m = 0; m < nEqs; m++) {
                    if (TT[k] > -1) {
                        Wc[m] = (WL[m] + WR[m]) / 2;
                    } else {
                        Wc[m] = WR[m];
                    }
                    for (int d = 0; d < dim; d++) {
                        dWc[nEqs * d + m] = (dWL[nEqs * d + m] + dWR[nEqs * d + m]) / 2 + beta0 * (WR[m] - WL[m]) / dL * n[k][p][d];
                    }
                }
                fvn = eqn.numericalDiffusiveFlux(Wc, dWc, n[k][p], TT[k], elemData);
            }

            for (int m = 0; m < nEqs; m++) {
                double dWsum = 0;
                if (TT[k] > -1) {
                    for (int d = 0; d < dim; d++) {
                        dWsum += (dWL[nEqs * d + m] + dWR[nEqs * d + m]) / 2 * n[k][p][d];
                    }
                }
                // artificial viscosity: central flux of the gradient and the jump penalty
                // beta0 [W] / dL as in DDG (without the penalty the flux is not stable);
                // the equation-wise damping dampInner acts also on the faces
                double avFlux = 0;
                if (TT[k] > -1) {
                    double epsFace = 0.5 * (eps + elems[TT[k]].eps) + dampConst + 0.5 * (dampInner[m] + elems[TT[k]].dampInner[m]);
                    avFlux = epsFace * (dWsum + beta0 * (WR[m] - WL[m]) / dL);
                }
                for (int j = 0; j < nBasis; j++) {
                    double jwb = Jac * weight * baseLeft[j];
                    if (eqn.isConvective()) {
                        if(m > 0){
                            K[nBasis * m + j] -= jwb * (fn[m] - vn * Wale[m]);
                            if (TT[k] > -1) {
                                K[nBasis * m + j] += avFlux * jwb;
                            }
                        } else {
                            K[nBasis * m + j] -= jwb * fn[m];
                        }
                    }
                    if (eqn.isDiffusive() && m > 0) {
                        K[nBasis * m + j] += jwb * fvn[m];
                        if (TT[k] > -1) {
                            K[nBasis * m + j] -= c_IP * penaltyCoef[m] * jwb * (WL[m] - WR[m]);
                        } else if (eqn.isIPFace(TT[k])) {
                            K[nBasis * m + j] -= c_IP * penaltyCoef[m] * jwb * (WL[m] - WR[m]);
                            //System.out.println(u[1]);
                        }
                    }
                }
                if (KR != null) {
                    int nRBasis = elems[TT[k]].nBasis;
                    for (int j = 0; j < nRBasis; j++) {
                        double jwb = Jac * weight * baseRight[j];
                        if (eqn.isConvective()) {
                            if(m > 0){
                                KR[nRBasis * m + j] -= jwb * (fn[m] - vn * Wale[m]);
                                KR[nRBasis * m + j] += avFlux * jwb;
                            } else {
                                KR[nRBasis * m + j] -= jwb * fn[m];
                            }
                        }
                        if (eqn.isDiffusive() && m > 0) {
                            KR[nRBasis * m + j] += jwb * fvn[m];
                            KR[nRBasis * m + j] -= c_IP * penaltyCoef[m] * jwb * (WL[m] - WR[m]);
                        }
                    }
                }
            }
        }
    }

    // Aplikace limiteru
    @Override
    public void limiter(boolean isFirstIter) {
        eps = 0;
        c_IP = 0;
        if (elemType.order > 1) {
            // max eigenvalue
            double lam = eqn.maxEigenvalue(calculateAvgW(), elemData);

            // artificial viscosity
            if (dampTol > 0) {
                double g_shock = shock_senzor(dampTol);
                eps = lam * elemSize / elemType.order * g_shock;
            }

            if (dampInnerTol > 0) {
                // inner damping based on artificial viscosity
                double[] g_shockInner = eqn.combineShockSensors(shock_senzor_all_eqn(dampInnerTol));
                if (isFirstIter && !par.continueComputation) {
                    for (int i = 0; i < g_shockInner.length; i++) {
                        // g_shockInner[i] = 1;
                    }
                }

                for (int m = 0; m < nEqs; m++) {
                    double indicator = Math.max(g_shockInner[m], innerIndicatorOld[m]);
                    innerIndicatorOld[m] = 0.1 * indicator;
                    if (dampInnerCoef != null) {
                        if (dampInnerCoef.length == 1) {
                            dampInner[m] = dampInnerCoef[0] * indicator;
                        } else {
                            dampInner[m] = dampInnerCoef[m] * indicator;
                        }
                    } else {
                        dampInner[m] = lam * elemSize / elemType.order * indicator;
                    }
                }
            }

            if (eqn.isDiffusive()) {
                c_IP = penalty; // * elemSize;
            }
        }
    }

    //__________________________________________________________________________
    public double shock_senzor(double kap) {
        double Se = 0;
        double pod = 0;

        double[][] base = Int.basisVolume;
        double[] Jac = Int.JacobianVolume;
        double[] weights = Int.weightsVolume;

        double[] rhoTrunCoef = new double[nBasis];
        if (elemType.order > 2) {
            for (int i = 0; i < nBasis; i++) {
                for (int j = 0; j < nBasis; j++) {
                    rhoTrunCoef[i] += TrunOrd[i][j] * W[j];
                }
            }
        } else {
            double[] Ws = calculateAvgW();
            if ("taylor".equals(basis.basisType)) {
                rhoTrunCoef[0] = Ws[0];
            } else {
                Arrays.fill(rhoTrunCoef, Ws[0]);
            }
        }
        for (int p = 0; p < Int.nIntVolume; p++) { // hodnoty funkci f a g v integracnich bodech
            double rhoInt = 0;
            double rhoTrun = 0;
            for (int m = 0; m < nBasis; m++) {
                rhoInt += W[m] * base[p][m];
                rhoTrun += rhoTrunCoef[m] * base[p][m];
            }
            Se += Jac[p] * weights[p] * (rhoInt - rhoTrun) * (rhoInt - rhoTrun);
            pod += Jac[p] * weights[p] * rhoInt * rhoInt;
        }
        Se = Math.log10(Math.abs(Se / pod));
        double S0 = Math.log10(1. / Math.pow(elemType.order - 1, 4.0));
        double shock = 0.5 * (1 + Math.sin(Math.PI * (Se - S0) / (2 * kap)));

        if (Se < S0 - kap) {
            shock = 0;
        }
        if (Se > S0 + kap) {
            shock = 1;
        }

        if (Double.isNaN(shock)) {
            return 0;
        } else {
            return shock;
        }
    }

    //__________________________________________________________________________
    public double[] shock_senzor_all_eqn(double kap) {

        double[][] base = Int.basisVolume;
        double[] Jac = Int.JacobianVolume;
        double[] weights = Int.weightsVolume;

        double[] shock = new double[nEqs];
        for (int m = 0; m < nEqs; m++) {
            double Se = 0;
            double pod = 0;
            double[] varTrunCoef = new double[nBasis];
            if (elemType.order > 2) {
                for (int i = 0; i < nBasis; i++) {
                    for (int j = 0; j < nBasis; j++) {
                        varTrunCoef[i] += TrunOrd[i][j] * W[m * nBasis + j];
                    }
                }
            } else {
                double[] Ws = calculateAvgW();
                if ("taylor".equals(basis.basisType)) {
                    varTrunCoef[0] = Ws[m];
                } else {
                    Arrays.fill(varTrunCoef, Ws[m]);
                }
            }
            for (int p = 0; p < Int.nIntVolume; p++) { // hodnoty funkci f a g v integracnich bodech
                double varInt = 0;
                double varTrun = 0;
                for (int i = 0; i < nBasis; i++) {
                    varInt += W[m * nBasis + i] * base[p][i];
                    varTrun += varTrunCoef[i] * base[p][i];
                }
                Se += Jac[p] * weights[p] * (varInt - varTrun) * (varInt - varTrun);
                pod += Jac[p] * weights[p] * varInt * varInt;
            }
            Se = Math.log10(Math.abs(Se / pod));
            double S0 = Math.log10(1. / Math.pow(elemType.order - 1, 4.0));
            shock[m] = 0.5 * (1 + Math.sin(Math.PI * (Se - S0) / (2 * kap)));

            if (Se < S0 - kap) {
                shock[m] = 0;
            }
            if (Se > S0 + kap) {
                shock[m] = 1;
            }
            if (Double.isNaN(shock[m])) {
                shock[m] = 0;
            }
        }

        return shock;
    }

    public double shock_senzor2() {
        double shock = 0;
        double sumS = 0;
        double rhoLmax = 0;
        for (int k = 0; k < nFaces; k++) {
            for (int p = 0; p < Int.faces[k].nIntEdge; p++) { // edge integral
                double[] baseLeft = Int.faces[k].basisFaceLeft[p];
                double Jac = Int.faces[k].JacobianFace[p];
                double weight = Int.faces[k].weightsFace[p];
                double[] baseRight = null;
                if (TT[k] > -1) {
                    baseRight = Int.faces[k].basisFaceRight[p];
                }

                double rhoL = 0;
                for (int j = 0; j < nBasis; j++) {
                    rhoL += W[j] * baseLeft[j];
                }
                double rhoR = rhoL;
                if (TT[k] > -1) {
                    double[] WRp = elems[TT[k]].W;
                    rhoR = 0;
                    for (int j = 0; j < elems[TT[k]].nBasis; j++) {
                        rhoL += WRp[j] * baseRight[j];
                    }
                }

                shock += Jac * weight * (rhoL - rhoR);

                if (rhoL > rhoLmax) {
                    rhoLmax = rhoL;
                }
            }
            sumS += S[k];
        }
        return shock / rhoLmax / sumS / Math.pow(elemSize, par.order / 2.0);
    }

    public void computeMassMatrixAndBasisWeights() { // funkce pro generovani matic
        // integracni vzorec pro vypocet matice hmotnosti musi mit prislusny rad, zkontrolovat!!!!!!!!!!   

        double[][] base = Int.basisVolume;
        double[] Jac = Int.JacobianVolume;
        double[] weights = Int.weightsVolume;

        // matice hmotnosti
        for (int i = 0; i < nBasis; i++) {
            for (int j = 0; j < nBasis; j++) {
                for (int p = 0; p < Int.nIntVolume; p++) {
                    M[i][j] = M[i][j] + Jac[p] * weights[p] * base[p][i] * base[p][j];
                }
            }
            for (int p = 0; p < Int.nIntVolume; p++) {
                Is[i] = Is[i] + Jac[p] * weights[p] * base[p][i] / area;
            }
        }

        // initialization of mass matrixes
        for (int i = 0; i < nBasis; i++) {
            for (int j = 0; j < nBasis; j++) {
                Mo[i][j] = M[i][j];
                Mo2[i][j] = M[i][j];
            }
        }
    }

    public void recalculateMassMatrix() {
        double[][] base = Int.basisVolume;
        double[] Jac = Int.JacobianVolume;
        double[] weights = Int.weightsVolume;

        for (int i = 0; i < nBasis; i++) {
            for (int j = 0; j < nBasis; j++) {
                M[i][j] = 0;
                for (int p = 0; p < Int.nIntVolume; p++) {
                    M[i][j] = M[i][j] + Jac[p] * weights[p] * base[p][i] * base[p][j];
                }
            }
            Is[i] = 0;
            for (int p = 0; p < Int.nIntVolume; p++) {
                Is[i] = Is[i] + Jac[p] * weights[p] * base[p][i] / area;
            }
        }
    }

    public void computeOrderTruncationMatrix() { // truncation to linear order matrix
        if (elemType.order > 2) {
            double[][] base = Int.basisVolume;
            double[] Jac = Int.JacobianVolume;
            double[] weights = Int.weightsVolume;
            double[][] Xcoord = Int.transform.getX(Int.quadVolume.getCoords());

            int nLinearBasis = 1 + dim;

            double[][] Mhat = new double[nLinearBasis][nLinearBasis];
            double[][] T = new double[nLinearBasis][nBasis];

            for (int i = 0; i < nLinearBasis; i++) {
                for (int j = 0; j < nLinearBasis; j++) {
                    for (int p = 0; p < Int.nIntVolume; p++) {
                        double bi = taylorBase(i, Xcoord[p]);
                        double bj = taylorBase(j, Xcoord[p]);
                        Mhat[i][j] += Jac[p] * weights[p] * bi * bj;
                    }
                }
                for (int j = 0; j < nBasis; j++) {
                    for (int p = 0; p < Int.nIntVolume; p++) {
                        double bi = taylorBase(i, Xcoord[p]);
                        double bj = base[p][j];
                        T[i][j] += Jac[p] * weights[p] * bi * bj;
                    }
                }
            }
            TrunOrd = Mat.times(Mat.invert(Mhat), T);
            TrunOrd = Mat.times(Mat.transpose(T), TrunOrd);
            TrunOrd = Mat.times(Mat.invert(M), TrunOrd);
        }
    }

    double taylorBase(int i, double[] X) {
        if (i > 0) {
            return (X[i - 1] - Xs[i - 1]);
        } else {
            return 1;
        }
    }
    
    public boolean isJacobiMatrixAssembly(){
        return false;
    }
    
    public void residuumJacobi(double[][] ADiag, Implicit.Neighbour[] Sous){}
    
    public void residuumWallJacobi(int k, double[][] ADiag, Implicit.Neighbour Sous){}
}

