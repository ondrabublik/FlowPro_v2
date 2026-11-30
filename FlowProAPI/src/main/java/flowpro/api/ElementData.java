package flowpro.api;

import java.io.Serializable;

/**
 *
 * @author obublik
 */
public class ElementData implements Serializable {
    
    public double currentWallDistance;
    // largest wall distance of the element's vertices; for an element at the
    // wall the height of the first cell (wall boundary condition of omega)
    public double elemWallDistance;
    public double[] currentX;
    public double[] meshVelocity;
    public double currentT;
    public double[] integralMonitor;
    public double[] externalField;
    public int elemIndex;
    public double[] Wavg;
    public double elemSize;
    
    
    public ElementData(int dim) {
        currentX = new double[dim];
        meshVelocity = new double[dim];
    }
}
