/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.momentmetric;

import ij.IJ;
import ij.ImageJ;
import ij.ImagePlus;
import ij.Prefs;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.gui.NonBlockingGenericDialog;
import ij.gui.PointRoi;
import ij.gui.Roi;
import ij.measure.Measurements;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.plugin.filter.ParticleAnalyzer;
import ij.plugin.frame.RoiManager;
import ij.process.FloatPolygon;
import ij.process.ImageProcessor;

/**
 *
 * @author xiaochun
 */
public class PointCenroidMetric implements PlugIn{
    
ImagePlus experiment;
public int threshold=10;
public double radius=3;
public ResultsTable table = new ResultsTable(); 
boolean nonblocking_gd = false;
public String table_name = "Centroid Metric";

public boolean process(ImagePlus ip){
    experiment = ip;
    return process();
}

public boolean process(double x, double y, String RoiName){
    boolean suc = false;
    ImageProcessor ip=experiment.getProcessor();
    
    CentroidCirle cc = new CentroidCirle(x, y, radius);
    cc.computeCentroid(ip, threshold);
    if(cc.successful){                                                           
        table.incrementCounter();
        table.addValue("ROI", RoiName);
        table.addValue("channel(C)", experiment.getC());
        table.addValue("time(T)", experiment.getT());
        table.addValue("slice(Z)", experiment.getZ());
        table.addValue("x", x);
        table.addValue("y", y);
        table.addValue("xm(centroid)", cc.xm);
        table.addValue("ym(centroid)", cc.ym);
        table.addValue("intensity", cc.getIntensity());        
        table.addValue("intensity(centroid)", cc.getIntensityCentroid());        
        table.addValue("intensity_seg", cc.getIntensitySeg());
        table.addValue("area", cc.getArea());
        table.addValue("area(centroid)", cc.getAreaCentroid());
        table.addValue("area_seg", cc.getAreaSeg());
        
        //table.addValue("M10", moment.M10);
        //table.addValue("M01", moment.M01);     
        suc = true;
    }

    return suc;
}

public boolean process(Roi sel, String RoiName){
    boolean suc = false;
    if(sel != null) {
        if(sel.isArea()) {
            double[] xy = sel.getContourCentroid();
            if(xy!=null) suc = process(xy[0], xy[1], RoiName);            
        }
        else if(sel instanceof PointRoi){
            FloatPolygon points = sel.getFloatPolygon();             
            for(int i=0; i<points.npoints; i++){
                if(process(points.xpoints[i], points.ypoints[i], "Point_" + (i+1)))
                    suc = true;
            }             
        }
    }
    return suc;
}

public boolean process(){    
    //table.reset();
    Roi sel=experiment.getRoi();    
    if(sel!=null){        
        boolean suc = process(sel, experiment.getShortTitle());
        if(suc) table.show(table_name);
        return suc;
    }
    
    table.reset();
    boolean consistent = false;          
    RoiManager manager = RoiManager.getInstance();        
    if (manager == null) manager = new RoiManager();
    else{            
        boolean found = false;
        if (manager.getCount()>0) {            
            Roi[] rois = manager.getRoisAsArray();   
            int nrois = manager.getCount();
            for (int i=0; i<nrois; i++){                
                boolean suc = process(rois[i], manager.getName(i));
                if(suc) found = true;
                IJ.showProgress(i,nrois);
            }
        }
        if(found) consistent = true;
        else{
            manager.reset();
        }
    }

    if(!consistent){
        ImageProcessor img=experiment.getProcessor().duplicate();

        ImagePlus ip = new ImagePlus("threshold", img); 
        ip.show();
        img.setThreshold(threshold, img.maxValue(), ImageProcessor.NO_LUT_UPDATE);
        ParticleAnalyzer.setRoiManager(manager);
        ParticleAnalyzer particals = new ParticleAnalyzer(
                            ParticleAnalyzer.ADD_TO_MANAGER|ParticleAnalyzer.EXCLUDE_EDGE_PARTICLES|ParticleAnalyzer.SHOW_PROGRESS, 
                            Measurements.AREA, null, 0.0, Double.POSITIVE_INFINITY);
        particals.analyze(ip);
        //particals.run(byte_img);       

        boolean found = false;
        if (manager.getCount()>0) {            
            Roi[] rois = manager.getRoisAsArray();  
            int nrois = manager.getCount();
            for (int i=0; i<nrois; i++){                
                String label = manager.getName(i);
                //int f = manager.getSliceNumber(label);
                boolean suc = process(rois[i], label);
                if(suc) found = true;
                IJ.showProgress(i,nrois);
            }   
        }
        if(found) consistent = true;
    }
    
    if(consistent) table.show(table_name);
    
    return consistent;
}

    public void run(String arg) { 
        nonblocking_gd = arg.contains("nonblocking");
        boolean consistent;			
            do {
                    consistent=true;
                    if (!showDialog()) return;                    
                    //consistent = process();
            } while (!consistent);		
            
            process();
    }

	boolean showDialog() {
            int[] wList = WindowManager.getIDList();
            if (wList==null || wList.length<1) {
                    IJ.showMessage("Point Centroid Metric", "image required");
                    return false;
            }
            
	    threshold = (int)Prefs.get("moment.metric.threshold", 0);
            radius = Prefs.get("moment.metric.circle_radius", 3);
            
            String[] titles = new String[wList.length];
            for (int i=0; i<wList.length; i++) {
                    ImagePlus imp = WindowManager.getImage(wList[i]);
                    titles[i] = imp!=null?imp.getTitle():"";
            }
            
            GenericDialog gd = nonblocking_gd ? new NonBlockingGenericDialog("Centroid Metric") : new GenericDialog("Centroid Metric");
            gd.addChoice("image or time series", titles, titles[0]);
            gd.addNumericField("threshold:", threshold, 0);
            gd.addNumericField("circle radius:", radius, 2);
            gd.showDialog();
            if (gd.wasCanceled()) return false;

            int index1 = gd.getNextChoiceIndex();
            experiment = WindowManager.getImage(wList[index1]);
            threshold=(int)gd.getNextNumber();
            radius=gd.getNextNumber();
            
            if(radius<0){
                IJ.showMessage("warning", "the radius must be larger than 0");
                return false;
            }
            
	    Prefs.set("moment.metric.threshold", threshold);
            Prefs.set("moment.metric.circle_radius", radius);
            
	    // explicitly save the preferences _now_
	    Prefs.savePreferences();	
            return true;
	}

	void error() {
		IJ.showMessage("Moment Metric", "an image is required");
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
		Class<?> clazz = PointCenroidMetric.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// open the sample file
		ImagePlus image = IJ.openImage("I:\\felix\\image_processing_course\\03-imagej_plugins\\moment_metric_area_selection.tif");
		image.show();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "nonblocking");
	}

}
