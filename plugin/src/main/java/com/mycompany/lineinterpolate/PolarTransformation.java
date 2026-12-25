/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.lineinterpolate;

import ij.IJ;
import ij.ImageJ;
import ij.ImagePlus;
import ij.Prefs;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.gui.Line;
import ij.gui.NonBlockingGenericDialog;
import ij.gui.Roi;
import ij.plugin.PlugIn;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;


/**
 *
 * @author xiaochun
 */
public class PolarTransformation implements PlugIn {

ImagePlus experiment;

public int line_length=10;
public int num_angles=20;

protected LineInterpolate line_interploation = new LineInterpolate();

public PolarTransformation() {
    line_interploation.wide = (int)Prefs.get("line.interpolation.width", 0);
    line_interploation.oversampling = (int)Prefs.get("line.interpolation.oversampling", 0);    
}

public static void setPreference(int num_angles, int line_length){
   
    // save key/value pairs
    Prefs.set("polar.line.num_angles", num_angles);
    Prefs.set("polar.line.length", line_length);    

    // explicitly save the preferences _now_
    Prefs.savePreferences();	
}

boolean nonblocking_gd=false;

double[] COSA, SINA;
protected void compute_cos_sin(){
    COSA = new double[num_angles];
    SINA = new double[num_angles];
    for(int a=0; a<num_angles; a++){
            double theta = a*2*Math.PI/num_angles;                            
            COSA[a] = Math.cos(theta);
            SINA[a] = Math.sin(theta);
    }
}

public boolean process(ImagePlus ip){
    experiment = ip;   
    return process();
}

FloatProcessor max_intensity_map;
FloatProcessor max_radius_map;

protected Point2D.Double process(ImageProcessor img, double x0, double y0){
    double[][] lines_samples = new double[num_angles][];
    //int[] steps = new int[num_angles];        
    int min_steps = -1;

    for(int a=0; a<num_angles; a++){
        //double theta = a*2*Math.PI/num_angles;                            
        //double cost = Math.cos(theta);
        //double sint = Math.sin(theta);
        double cost = COSA[a];
        double sint = SINA[a];            
        double x1=x0+line_length*cost;
        double y1=y0+line_length*sint;
        Line line = new Line(x0,y0,x1,y1);
        //overlay_lines.add(line);
        line_interploation.process(img, line);
        int step = line_interploation.steps;
        if(min_steps<0 || min_steps>step) min_steps = step;

        double[] samples=line_interploation.getSamples();  
        lines_samples[a] = samples;
    } 

    double[] x_array=line_interploation.getX_array();         
    double max_intensity = -1;
    double max_radius = -1;
    for(int s=0; s<min_steps; s++){
        double sum = 0;     
        double r = x_array[s];
        for(int a=0; a<num_angles; a++){
            double t = lines_samples[a][s];
            if(t>0) sum += t;
        }
        sum = sum*r;
        if(max_radius<0 || max_intensity<sum){
            max_intensity = sum;
            max_radius = r;
        }
    }
    
    return new Point2D.Double(max_radius, max_intensity);
        
}

protected void process(ImageProcessor img, Roi roi){   
    int w = img.getWidth();
    int h = img.getHeight();
    max_intensity_map = new FloatProcessor(w,h);
    max_radius_map = new FloatProcessor(w,h);
    
    int minx = 0;
    int miny = 0;
    int maxx = w;
    int maxy = h;
    
    boolean use_roi = (roi!=null && roi.isArea());
    if(use_roi){
        Rectangle2D.Double rect = roi.getFloatBounds();
        minx = (int)Math.floor(rect.x);
        miny = (int)Math.floor(rect.y);
        maxx = (int)Math.ceil(rect.x + rect.width);
        maxy = (int)Math.ceil(rect.y + rect.height);
    }
    
    minx = Math.max(minx, line_length);
    miny = Math.max(miny, line_length);
    maxx = Math.min(maxx, w-line_length-1);
    maxy = Math.min(maxy, h-line_length-1);
    
    if(use_roi){
        for(int x=minx; x<=maxx; x++){
            for(int y=miny; y<=maxy; y++){
                if(roi.contains(x, y)){
                    Point2D.Double maxima = process(img, x, y);
                    max_radius_map.setf(x, y, (float)maxima.x);
                    max_intensity_map.setf(x, y, (float)maxima.y);
                }

            }                
        }
    }
    else {
           for(int x=minx; x<=maxx; x++){
            for(int y=miny; y<=maxy; y++){                
                Point2D.Double maxima = process(img, x, y);
                max_radius_map.setf(x, y, (float)maxima.x);
                max_intensity_map.setf(x, y, (float)maxima.y);                
            }  
            IJ.showProgress(x, w);
        }
    }
    
    IJ.showProgress(1.0);
}


    protected boolean process(){
        boolean consistent = true;
        Roi sel=experiment.getRoi();
        line_interploation.retrive_pixel_size(experiment);
        compute_cos_sin();
        line_interploation.wide = (int)Prefs.get("line.interpolation.width", 0);
        line_interploation.oversampling = (int)Prefs.get("line.interpolation.oversampling", 0);
        process(experiment.getProcessor(), sel);
        String title = experiment.getTitle();
        if(max_radius_map!=null){
            ImagePlus max_radius_ip = new ImagePlus("MAX_R_"+title, max_radius_map);
            max_radius_ip.show();
        }

        if(max_intensity_map!=null){
            ImagePlus max_inten_ip = new ImagePlus("MAX_INT_"+title, max_intensity_map);
            max_inten_ip.show();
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
                    IJ.showMessage("Polar Lines", "image required");
                    return false;
            }
		
	    // retrieve the values (with default values)
	    num_angles = (int)Prefs.get("polar.line.num_angles", 0);
	    line_length = (int)Prefs.get("polar.line.length", 0);            
            
            if(num_angles<=0) num_angles = 1;
            if(line_length<=0) line_length = 1;

            String[] titles = new String[wList.length];
            for (int i=0; i<wList.length; i++) {
                    ImagePlus imp = WindowManager.getImage(wList[i]);
                    titles[i] = imp!=null?imp.getTitle():"";
            }

            //NonBlockingGenericDialog gd = new NonBlockingGenericDialog("Line Interpolation");
            GenericDialog gd = nonblocking_gd ? new NonBlockingGenericDialog("Line Interpolation") : new GenericDialog("Line Interpolation");            
            gd.addChoice("image or time series", titles, titles[0]);
            
            gd.addNumericField("num_angles:", num_angles, 0);
            gd.addNumericField("line_length:", line_length, 0);           
            
            gd.showDialog();
            if (gd.wasCanceled()) return false;

            int index1 = gd.getNextChoiceIndex();
            experiment = WindowManager.getImage(wList[index1]);
            num_angles=(int)gd.getNextNumber();
            line_length=(int)gd.getNextNumber();
                        
            if(num_angles<=0) num_angles = 1;
            if(line_length<=0) line_length = 1;
		
            // save key/value pairs
	    Prefs.set("polar.line.num_angles", num_angles);
	    Prefs.set("polar.line.length", line_length);
                        
	    // explicitly save the preferences _now_
	    Prefs.savePreferences();	
            return true;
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
		Class<?> clazz = PolarTransformation.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// open the sample file
                //IJ.open("I:\\felix\\endosome_tracking\\AVG_Cell1_10sec_10min_noSR_Z_AMP.tif");
                IJ.open("I:\\felix\\endosome_tracking\\AVG_Cell1_10sec_10min_noSR_Z.tif");
		//ImagePlus image = IJ.openImage("I:\\felix\\image_processing_course\\03-imagej_plugins\\t=59_edge_line.tif");
		//image.show();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "");
	}
}
