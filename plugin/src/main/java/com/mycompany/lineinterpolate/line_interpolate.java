package com.mycompany.lineinterpolate;

import ij.*;
import ij.plugin.*;
import ij.process.*;
import ij.gui.*;
import ij.measure.Calibration;
import java.awt.*;
import java.lang.Math;

public class line_interpolate implements PlugIn {

ImagePlus experiment;

//public boolean show_dialog = true;
public int oversampling=10;
public int wide=20;
public boolean output_text = true;

boolean nonblocking_gd=false;
 
public boolean process(ImagePlus ip){
    experiment = ip;
    return process();
}

    public boolean process(){
        boolean consistent = true;
        Roi sel=experiment.getRoi();
        if(sel != null) {
                if(sel.isLine()) {
                        Polygon po=sel.getPolygon();
                        int x0=po.xpoints[0]; int y0=po.ypoints[0];
                        int x1=po.xpoints[1]; int y1=po.ypoints[1];
                        int dx=x1-x0; 
                        int dy=y1-y0;
                        double d=Math.sqrt(dx*dx+dy*dy);
                        int steps=(int)Math.ceil(d*oversampling)+1;
                        double stepl=d/(steps-1); // longtudinal step
                        double step=1.0/oversampling;
                        int w2=(wide*oversampling+1)/2;

                        double[] samples=new double[steps];
                        double[] x_array=new double[steps];

                        //int width=experiment.getWidth();
                        //int height=experiment.getHeight();
                        //ImageStack es=experiment.getImageStack();
                        ImageProcessor ip=experiment.getProcessor();//es.getProcessor(f+1);

                        double Lx=(dx/d)*stepl; // directional step
                        double Ly=(dy/d)*stepl;
                        double Ox=-(dy/d)*step; // orthogonal step
                        double Oy= (dx/d)*step;

                        
                        Calibration cal = experiment.getLocalCalibration();
                        double pixel_size = Double.NaN;
                        if(cal.scaled()){
                            String unit = cal.getUnit();
                            double v = cal.pixelWidth;
                            if("um".equalsIgnoreCase(unit)) v = v * 1000;
                            else if("micron".equalsIgnoreCase(unit)) v = v * 1000;
                            else if("mm".equalsIgnoreCase(unit)) v = v*1e6;
                            else if(!("nm".equalsIgnoreCase(unit))) v = Double.NaN;
                            pixel_size = v/1000;
                        }
                        
                        if(output_text){
                            if(!Double.isNaN(pixel_size)) IJ.log("postion(pixel)\t postion(um)\t intensity");
                            else IJ.log("postion in pixel\t intensity");
                        } 
                        
                        double acc;
                        for(int i=0; i<steps; i++) {
                                double Xl=x0+i*Lx;
                                double Yl=y0+i*Ly;
                                acc=0.;
                                for(int k=-w2; k<=w2; k++) acc+=ip.getInterpolatedPixel(Xl+Ox*k,Yl+Oy*k);
                                samples[i]=acc/(2*w2+1);
                                x_array[i] = i/(double)oversampling;
                                
                                if(output_text){
                                    if(!Double.isNaN(pixel_size)) IJ.log(""+ x_array[i] + "\t " + pixel_size*x_array[i] + "\t " + samples[i]);
                                    else IJ.log(""+x_array[i] + "\t " + samples[i]);
                                }
                        }
                                                
                        Plot plot = new Plot("Line interpolation", "pos (pixel)", "intensity", x_array, samples);
                        plot.show();

                } else {
                        consistent=false;
                        IJ.showMessage("no line selection");
                }
        } else {
                consistent=false;
                IJ.showMessage("no selection");
        }
        return consistent;
    }

    public void run(String arg) {     
        nonblocking_gd = arg.contains("nonblocking");
        boolean consistent;			
        do {
                consistent=true;
                if (!showDialog()) return;
                consistent = process();
        } while (!consistent);
    }

	boolean showDialog() {
            int[] wList = WindowManager.getIDList();
            if (wList==null || wList.length<1) {
                    IJ.showMessage("line integration", "image required");
                    return false;
            }
		
	    // retrieve the values (with default values)
	    wide = (int)Prefs.get("line.interpolation.width", 0);
	    oversampling = (int)Prefs.get("line.interpolation.oversampling", 0);
            output_text = (int)Prefs.get("line.interpolation.outputtext", 0)>0;
            
            if(wide<=0) wide = 1;
            if(oversampling<=0) oversampling = 1;

            String[] titles = new String[wList.length];
            for (int i=0; i<wList.length; i++) {
                    ImagePlus imp = WindowManager.getImage(wList[i]);
                    titles[i] = imp!=null?imp.getTitle():"";
            }

            //NonBlockingGenericDialog gd = new NonBlockingGenericDialog("Line Interpolation");
            GenericDialog gd = nonblocking_gd ? new NonBlockingGenericDialog("Line Interpolation") : new GenericDialog("Line Interpolation");
            gd.addMessage("image");
            gd.addChoice("image or time series", titles, titles[0]);

            gd.addMessage("width of line");
            gd.addNumericField("width of line:", wide, 0);
            gd.addNumericField("oversampling:", oversampling, 0);
            gd.addCheckbox("text output?", output_text);
            
            gd.showDialog();
            if (gd.wasCanceled()) return false;

            int index1 = gd.getNextChoiceIndex();
            experiment = WindowManager.getImage(wList[index1]);
            wide=(int)gd.getNextNumber();
            oversampling=(int)gd.getNextNumber();
            output_text = gd.getNextBoolean();
            
            if(wide<=0) wide = 1;
            if(oversampling<=0) oversampling = 1;
		
            // save key/value pairs
	    Prefs.set("line.interpolation.width", wide);
	    Prefs.set("line.interpolation.oversampling", oversampling);
            Prefs.set("line.interpolation.outputtext", output_text?1:0);
            
	    // explicitly save the preferences _now_
	    Prefs.savePreferences();	
            return true;
	}

	void error() {
		IJ.showMessage("line integrationT", "an image is required");
	}

        /**
	 * Main method for debugging.
	 *
	 * For debugging, it is convenient to have a method that starts ImageJ, loads
	 * an image and calls the plugin, e.g. after setting breakpoints.
	 *
	 * @param args unused
	 */
	public static void main(String[] args) {
		// set the plugins.dir property to make the plugin appear in the Plugins menu
		Class<?> clazz = line_interpolate.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// open the sample file
		ImagePlus image = IJ.openImage("I:\\felix\\image_processing_course\\03-imagej_plugins\\t=59_edge_line.tif");
		image.show();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "nonblocking");
	}

}

