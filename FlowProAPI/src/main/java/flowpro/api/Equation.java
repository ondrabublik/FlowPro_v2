package flowpro.api;

import java.io.*;

public interface Equation extends Serializable {
    
    /**
     * Here all the necessary parameters for the model are loaded. It is called right after
     * an instance is created. This method is always called, thus must be implemented properly.
     * @param props contains parameters loaded from the text file parameters.txt
     * @throws IOException 
     */
    public void init(FlowProProperties props) throws IOException;
    
    /**
     * Defines the number of equations in the model. Vectors such as W, WR, WL or Ws will be
     * allocated such that their length equals to the number of equations. This method is always
     * called, thus must be implemented properly.
     * @return number of equations 
     */
    public int nEqs();
    
    /**
     * Defines the spatial dimension. This method is always called, thus must be implemented
     * properly.
     * @return dimension
     */
    public int dim();
    
    /**
     * Prescribes the boundary condition based on the boundary type. Method is always called, thus
     * must be implemented properly.
     * @param WL left value of the approximate solution at the boundary
     * @param n unit outward normal
     * @param boundaryType a negative integer which may correspond to wall, inlet, outlet etc.
     * @param elemData contains some parameters of the adjoined mesh element which may or may not
     * be useful
     * @return value at the boundary
     */
    public double[] boundaryValue(double[] WL, double[] n,
            int boundaryType, ElementData elemData);
    
    /**
     * Defines initial condition which is constant at the whole domain. This method is called
     * only if initial condition are not provided in the text file initW.txt.
     * @return initial value of the solution
     */
    public double[] constInitCondition();
    
    /**
     * Called ones at the beginning of the computation.
     * @param t
     * @param dt
     */
    public void setState(double t, double dt); // called ones at the begining of the iteration 
    
    /**
     * Return true if the Jacobi matrix of the equations is presented.
     * @return boolean
     */
    public boolean isEquationsJacobian();
    
    // convection term
    /**
     * True if the convective flux is presented
     * @return boolean
     */
    public boolean isConvective();
    public double[] convectiveFlux(double[] W, double[] n, ElementData elemData);
    public double[] numericalConvectiveFlux(double[] WL, double[] WR, double[] n, int TT, ElementData elemData);
    public double[] convectiveFluxJacobian(double[] W, double[] n, ElementData elemData);

    // diffusion term (viscosity)
    // convection term
    /**
     * True if the diffusive flux is presented
     * @return boolean
     */
    public boolean isDiffusive();
    public double[] diffusiveFlux(double[] W, double[] dW, double n[], ElementData elemData);
    public double[] numericalDiffusiveFlux(double[] W, double[] dW, double[] n, int TT, ElementData elemData); // direct discontinuous Galerkin
    public double[] diffusiveFluxJacobian(double[] W, double[] dW, double n[], ElementData elemData);

    // source term
    // convection term
    /**
     * True if the source term is presented
     * @return boolean
     */
    public boolean isSourcePresent();
    public double[] sourceTerm(double[] W, double[] dW, ElementData elemData);
    public double[] sourceTermJacobian(double[] W, double[] dW, ElementData elemData);

    /**
     * Power of the turbulent part of the momentum flux through an interface on
     * the jump of the velocity (per unit area), i.e. the production of the
     * turbulent energy that agrees with the numerical momentum flux. It does
     * not depend on the orientation of the face. Only for models that support
     * the parameter p0Production.
     *
     * @param W value on the face (as in numericalDiffusiveFlux)
     * @param dW gradient on the face (as in numericalDiffusiveFlux)
     * @param jump W_R - W_L
     * @param n unit normal from L to R
     * @param elemData
     * @return production per unit area of the face
     */
    default double faceProduction(double[] W, double[] dW, double[] jump, double[] n, ElementData elemData) {
        throw new UnsupportedOperationException("the model " + getClass().getSimpleName()
                + " does not support the parameter p0Production");
    }

    /**
     * Source term with a given production of the turbulent energy (see
     * faceProduction).
     *
     * @param W
     * @param dW
     * @param production production of the turbulent energy per unit volume,
     * before the limiters of the model
     * @param elemData
     * @return source term
     */
    default double[] sourceTerm(double[] W, double[] dW, double production, ElementData elemData) {
        throw new UnsupportedOperationException("the model " + getClass().getSimpleName()
                + " does not support the parameter p0Production");
    }
    
    /**
     * Function compute max eigenvalue.
     * @param W
     * @param elemData
     * @return max eigenvalue of the system of equations
     */
    public double maxEigenvalue(double[] W, ElementData elemData);
    
    public boolean isIPFace(int TT); // for penalty application  
	
	abstract public double pressure(double[] W); // to be replaced by normalStress

	public double[] stressVector(double[] W, double[] dW, double[] normal);

    public void saveReferenceValues(String filePath) throws IOException;
    
    public double[] getReferenceValues();
    
    public double[] getResults(double[] W, double[] dW, double[] X, String name);

    /**
     * Results of models that need more than the solution. The postprocessing
     * fills in the wall distance (currentWallDistance, elemWallDistance) when
     * the file wallDistance.txt exists, the other data are not set. The default
     * implementation calls getResults without elemData.
     */
    default double[] getResults(double[] W, double[] dW, double[] X, String name, ElementData elemData) {
        return getResults(W, dW, X, name);
    }
    
    public double[] combineShockSensors(double[] shock);

    /**
     * Admissibility of a state for the positivity preserving limiter (e.g.
     * positive density and pressure). The set of admissible states must be
     * convex. The default implementation accepts every state, i.e. the limiter
     * does nothing.
     *
     * @param W state (must not be modified)
     * @return true if the state is admissible
     */
    default boolean isAdmissible(double[] W) {
        return true;
    }
}
