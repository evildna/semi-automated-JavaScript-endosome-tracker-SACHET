package com.mycompany.momentmetric;

import ij.*;
import ij.plugin.*;
import ij.process.*;
import ij.gui.*;
import ij.measure.Measurements;
import ij.measure.ResultsTable;
import ij.plugin.filter.ParticleAnalyzer;
import ij.plugin.frame.RoiManager;
import java.lang.Math;

public class Moment_Metric implements PlugIn {

ImagePlus experiment;
public int threshold=10;
public ResultsTable table = new ResultsTable(); 
boolean nonblocking_gd = false;
public String table_name = "Moment Metric";

public boolean process(ImagePlus ip){
    experiment = ip;
    return process();
}

public boolean process(Roi sel, String RoiName){
    boolean consistent = true;
    if(sel != null) {
            if(sel.isArea()) {
                ImageProcessor ip=experiment.getProcessor();
                MomentRegion moment = new MomentRegion(sel);
                moment.compute_moment(ip, threshold);
                if(moment.successful){                                                           
                    table.incrementCounter();
                    table.addValue("ROI", RoiName);
                    table.addValue("M00", moment.M00);
                    table.addValue("M10", moment.M10);
                    table.addValue("M01", moment.M01);
                    table.addValue("u20", moment.u20);
                    table.addValue("u02", moment.u02);                                        
                    table.addValue("u11", moment.u11);
                    table.addValue("xm(centroid)", moment.xm);
                    table.addValue("ym(centroid)", moment.ym);     
                    table.addValue("separation", moment.seperation);     
                    table.addValue("theta(degree)", -moment.theta*180/Math.PI);                                                                   
                }

            } else {
                    consistent=false;
                    //IJ.showMessage("no area selection");
            }
    } else {
            consistent=false;
            //IJ.showMessage("no selection");
    }
    return consistent;
}

public boolean process(){    
    table.reset();
    Roi sel=experiment.getRoi();    
    if(sel!=null){
        boolean suc = process(sel, experiment.getShortTitle());
        if(suc) table.show(table_name);
        return suc;
    }
    boolean consistent = false;           
    RoiManager manager = RoiManager.getInstance();        
    if (manager == null) manager = new RoiManager();
    else{            
        boolean found = false;
        if (manager.getCount()>0) {            
            Roi[] rois = manager.getRoisAsArray();   
            int nrois = manager.getCount();
            //if(nrois>0) table.reset();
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
        int w = img.getWidth();
        int h = img.getHeight();
//            ByteProcessor byte_img = new ByteProcessor(w, h);
//            byte[] bytes = (byte[]) byte_img.getPixels();
//            for(int i=0; i<w*h; i++) bytes[i] = img.getf(i)>threshold ? (byte) 255 : 0;        
//            ImagePlus ip = new ImagePlus("threshold", byte_img);       
//            ip.show();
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
            //if(nrois>0) table.reset();
            for (int i=0; i<nrois; i++){                
                String label = manager.getName(i);
                //int f = manager.getSliceNumber(label);
                boolean suc = process(rois[i], label);
                if(suc) found = true;
                IJ.showProgress(i,nrois);
            }
//            String[] labels = manager.getList().getSelectedItems();
//            Hashtable<String, Roi> table = (Hashtable<String, Roi>)manager.getROIs();
//            for (String label : labels) {
//                int slice = manager.getSliceNumber(label);
//                Roi roi = table.get(label);
//                
//            }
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
                    IJ.showMessage("Moment Metric", "image required");
                    return false;
            }
            
	    threshold = (int)Prefs.get("moment.metric.threshold", 0);
            
            String[] titles = new String[wList.length];
            for (int i=0; i<wList.length; i++) {
                    ImagePlus imp = WindowManager.getImage(wList[i]);
                    titles[i] = imp!=null?imp.getTitle():"";
            }
            
            GenericDialog gd = nonblocking_gd ? new NonBlockingGenericDialog("Moment Metric") : new GenericDialog("Moment Metric");
            gd.addChoice("image or time series", titles, titles[0]);
            gd.addNumericField("threshold:", threshold, 0);
            gd.showDialog();
            if (gd.wasCanceled()) return false;

            int index1 = gd.getNextChoiceIndex();
            experiment = WindowManager.getImage(wList[index1]);
            threshold=(int)gd.getNextNumber();

	    Prefs.set("moment.metric.threshold", threshold);
	 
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
		Class<?> clazz = Moment_Metric.class;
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

