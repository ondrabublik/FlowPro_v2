package flowpro.user.equation;

import flowpro.api.FlowProProperties;
import java.io.IOException;

/**
 * Spalart-Allmaras model with the algebraic Bas-Cakmakcioglu transition model
 * (SA-BCM): the production term is multiplied by the intermittency
 *
 * gamma_BC = 1 - exp(-sqrt(Term1) - sqrt(Term2)),
 * Term1 = max(Re_theta - Re_theta_c, 0) / (xi1 Re_theta_c),
 * Term2 = max(nu_t / (xi2 nu), 0),
 * Re_theta = Re_v / 2.193, Re_v = rho d^2 Omega / mu,
 * Re_theta_c = 803.73 (Tu + 0.6067)^-1.027 (Tu in percent).
 *
 * Cakmakcioglu, Bas, Kaynak: A correlation-based algebraic transition model,
 * Proc. IMechE Part C 232 (2018), 3915-3929.
 *
 * Parameters: tuInf (free stream turbulence intensity in percent),
 * xi1 (0.002), xi2 (0.02). The free stream vtIn should be small (0.01-0.025
 * as recommended by NASA TMR), otherwise Term2 switches the production on in
 * the laminar boundary layer.
 *
 * The inner damping (dampInnerTol > 0) uses the sensor of the nu~ equation
 * itself for nu~ (the flow equations keep the density sensor), so
 * dampInnerCoef = 0 0 0 0 c smooths only the overshoots of nu~ at the
 * transition front, which would otherwise switch Term2 on upstream of it.
 *
 * @author obublik
 */
public class SpalartAllmarasTrans extends SpalartAllmaras {

    double tuInf;
    double xi1;
    double xi2;
    double ReThetaC;

    @Override
    public void init(FlowProProperties props) throws IOException {
        super.init(props);

        tuInf = props.getDouble("tuInf");
        xi1 = props.getDouble("xi1");
        xi2 = props.getDouble("xi2");
        ReThetaC = 803.73 * Math.pow(tuInf + 0.6067, -1.027);
    }

    @Override
    protected double productionFactor(double rho, double Om, double D, double chi, double fv1) {
        double Rev = rho * D * D * Om * Re; // mu = 1/Re in solver units
        double ReTheta = Rev / 2.193;
        double term1 = Math.max(ReTheta - ReThetaC, 0) / (xi1 * ReThetaC);
        double term2 = Math.max(chi * fv1 / xi2, 0);
        return 1 - Math.exp(-(Math.sqrt(term1) + Math.sqrt(term2)));
    }

    @Override
    public double[] combineShockSensors(double[] shock) {
        double nuSensor = shock[dim + 2];
        super.combineShockSensors(shock);
        shock[dim + 2] = nuSensor;
        return shock;
    }
}
