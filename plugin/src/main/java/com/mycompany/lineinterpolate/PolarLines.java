/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.lineinterpolate;

import ij.IJ;
import ij.ImagePlus;
import ij.Prefs;
import ij.WindowManager;
import ij.gui.GenericDialog;
import ij.gui.Line;
import ij.gui.NonBlockingGenericDialog;
import ij.gui.Overlay;
import ij.gui.PointRoi;
import ij.gui.PolygonRoi;
import ij.gui.Roi;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.process.FloatPolygon;
import ij.process.ImageProcessor;
import java.awt.Color;
import java.awt.geom.Line2D;
import java.awt.geom.Point2D;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;


/**
 *
 * @author xiaochun
 */
public class PolarLines implements PlugIn {

ImagePlus experiment;

public int line_length=10;
public int num_angles=20;
public boolean output_text = false;
public Overlay overlay_lines = new Overlay();

protected LineInterpolate line_interploation = new LineInterpolate();

public PolygonMeasurement measument;
public PolygonMeasurement hull_measument;
public ResultsTable table = new ResultsTable(); 

public final static boolean show_maxima_location = false;

public PolarLines() {
    loadPreference();
}

public void loadPreference(){
    int prfe_line_width = (int)Prefs.get("line.interpolation.width", 0);
    int pref_oversampling = (int)Prefs.get("line.interpolation.oversampling", 0);  
    int pref_line_length = (int)Prefs.get("polar.line.length", 0);    
    int pref_num_angles = (int)Prefs.get("polar.line.num_angles", 0);   
    
    if(prfe_line_width>0) line_interploation.wide = prfe_line_width;
    if(pref_oversampling>0) line_interploation.oversampling = pref_oversampling;
    if(pref_line_length>0) line_length = pref_line_length;
    if(pref_num_angles>0) num_angles = pref_num_angles;
}

public static void setPreference(int num_angles, int line_length, boolean output_text){
//    this.num_angles = num_angles;
//    this.line_length = line_length;
//    this.output_text = output_text;
    
    // save key/value pairs
    Prefs.set("polar.line.num_angles", num_angles);
    Prefs.set("polar.line.length", line_length);
    Prefs.set("polar.line.outputtext", output_text?1:0);

    // explicitly save the preferences _now_
    Prefs.savePreferences();	
}

boolean nonblocking_gd=false;
 
public boolean process(ImagePlus ip){
    experiment = ip;
    line_interploation.retrive_pixel_size(ip);
    //table.reset();
    return process();
}

protected void process(double x0, double y0){    
        //ImageStack stack = new ImageStack(600,400);
        double[][] lines_samples = new double[num_angles][];
        List<Integer> steps = new ArrayList();
        List<Integer> maximas = new ArrayList();
        List<Line> lines_list = new ArrayList();
        List<Point2D.Double> max_Points = new ArrayList();
        List<Double> max_I = new ArrayList();

        double[] radius = null;
        int max_step = 0;
        overlay_lines = new Overlay();
        FloatPolygon poly = new FloatPolygon();
        for(int a=0; a<num_angles; a++){
            double theta = a*2*Math.PI/num_angles;                            
            double cost = Math.cos(theta);
            double sint = Math.sin(theta);
            double x1=x0+line_length*cost;
            double y1=y0+line_length*sint;
            Line line = new Line(x0,y0,x1,y1);
            lines_list.add(line);
            //overlay_lines.add(line);
            line_interploation.process(experiment, line);
            int step = line_interploation.steps;
            steps.add(step);

            double[] x_array=line_interploation.getX_array(); 
            double[] samples=line_interploation.getSamples();

            if(max_step<step){
                max_step=step;
                radius=x_array;
            }

//                            double MAX_Value = samples[0];
//                            double MIN_Value = samples[0];
//                            for(int i=1; i<step; i++){
//                                double t = samples[i];
//                                if(t>MAX_Value) MAX_Value = t;
//                                if(t<MIN_Value) MIN_Value = t;
//                            }                            
//                            double threshold = (MAX_Value+MIN_Value)/2.0;

            int maxima = search_first_local_maxmia(samples, 0);
            //int maxima = search_first_local_maxmia(samples);                            
            if(maxima>=0){
                double r = x_array[maxima];                 
                maximas.add(maxima);
                x1=x0+r*cost;
                y1=y0+r*sint;                            
                poly.addPoint(x1, y1);
                max_I.add(samples[maxima]);
                max_Points.add(new Point2D.Double(x1,y1));
            }

//                            Plot plot = new Plot("Line interpolation", "pos (pixel)", "intensity", x_array, samples);
//                            plot.setSize(600, 400);
//                            stack.addSlice("angle-"+a, plot.getProcessor());        
            lines_samples[a] = samples;

            if(output_text) line_interploation.print_line();
        } 

        if(poly.npoints>0){                            
            FloatPolygon poly_smooth = new FloatPolygon();

            Collections.sort(maximas);
            int median_radius = maximas.get(maximas.size()/2);

            boolean[] found = new boolean[num_angles];
            //double[] new_radius = new double[num_angles];
            maximas.clear();
            max_I.clear();
            max_Points.clear();
            for(int a=0; a<num_angles; a++){
                double theta = a*2*Math.PI/num_angles;                            
                double cost = Math.cos(theta);
                double sint = Math.sin(theta);

                double[] samples=lines_samples[a];
                int maxima = search_nearest_maxmia(samples, median_radius, 0);
                if(maxima>=0){
                    double r = radius[maxima]; 
                    maximas.add(maxima);
                    double x1=x0+r*cost;
                    double y1=y0+r*sint;                            
                    poly_smooth.addPoint(x1, y1);
                    max_I.add(samples[maxima]);
                    max_Points.add(new Point2D.Double(x1,y1));
                    //new_radius[a] = r;
                }
                found[a] = (maxima>=0);
            }
            
            Collections.sort(maximas);
            median_radius = maximas.get(maximas.size()/2);
            
            ImageProcessor img = experiment.getProcessor();

            PolygonRoi polygon = new PolygonRoi(poly, Roi.POLYGON);
            polygon.setStrokeColor(Color.red);
            overlay_lines.add(polygon);

            PolygonRoi polygon_smooth = new PolygonRoi(poly_smooth, Roi.POLYGON);
            polygon_smooth.setStrokeColor(Color.yellow);
            overlay_lines.add(polygon_smooth);

            FloatPolygon polygon_hull = MeasurementSubPixel.getFloatConvexHull(poly_smooth);
            if(polygon_hull!=null){
                PolygonRoi hull_polygon = new PolygonRoi(polygon_hull, Roi.POLYGON);
                overlay_lines.add(hull_polygon);                            

                hull_measument = new PolygonMeasurement(hull_polygon);

                FloatPolygon new_poly_smooth = new FloatPolygon();
                int pa1 = 0;
                double[] angles_smooth = MeasurementSubPixel.getAngles(poly_smooth, x0, y0);
                double[] angles_hull = MeasurementSubPixel.getAngles(polygon_hull, x0, y0);

                for(int a=0; a<num_angles; a++){
                    double x1 = poly_smooth.xpoints[pa1];
                    double y1 = poly_smooth.ypoints[pa1];
                    if(found[a]){                                        
                        new_poly_smooth.addPoint(x1, y1);
                        pa1 = (pa1+1)%poly_smooth.npoints;
                    }
                    else{                                        
                        Line line = lines_list.get(a);
                        Line2D.Double line1 = new Line2D.Double(line.x1d,line.y1d,line.x2d,line.y2d);                                        
                        double a0 = a*2*Math.PI/num_angles;                                        

                        //search the intersection of line and smooth polygon
                        Point2D.Double p1=null;
                        int nexti = (pa1+1)%poly_smooth.npoints;
                        double a1 = angles_smooth[pa1];
                        double a2 = angles_smooth[nexti];
                        double d1 = MeasurementSubPixel.getIntevelAngle(a0, a1);
                        double d2 = MeasurementSubPixel.getIntevelAngle(a0, a2);
                        double da = MeasurementSubPixel.getIntevelAngle(a1, a2);                                        
                        if((d1+d2>da)==false){                                                
                            double x2 = poly_smooth.xpoints[nexti];
                            double y2 = poly_smooth.ypoints[nexti];
                            Line2D.Double line2 = new Line2D.Double(x1,y1,x2,y2);
                            p1 = MeasurementSubPixel.findLineSegmentIntersection(line1, line2);                                                                                        
                        }

                        //search the intersection of line and hull polygon
                        Point2D.Double p2=null;
                        int npoints = polygon_hull.npoints;
                        for(int i=0; i<=npoints; i++){
                            nexti = (i+1)%npoints;
                            a1 = angles_hull[i%npoints];
                            a2 = angles_hull[nexti];
                            d1 = MeasurementSubPixel.getIntevelAngle(a0, a1);
                            d2 = MeasurementSubPixel.getIntevelAngle(a0, a2);
                            da = MeasurementSubPixel.getIntevelAngle(a1, a2);                                        
                            if((d1+d2>da)==false){                                                
                                double xx1 = polygon_hull.xpoints[i];
                                double yy1 = polygon_hull.ypoints[i];                                                
                                double x2 = polygon_hull.xpoints[nexti];
                                double y2 = polygon_hull.ypoints[nexti];
                                Line2D.Double line2 = new Line2D.Double(xx1,yy1,x2,y2);
                                p2 = MeasurementSubPixel.findLineSegmentIntersection(line1, line2);
                                break;                   
                            }
                        }

                        double I1 = p1==null? 0 : img.getInterpolatedPixel(p1.x,p1.y);
                        double I2 = p2==null? 0 : img.getInterpolatedPixel(p2.x,p2.y);
                        if(I1>0 && I2>0){
                            if(I2>I1) new_poly_smooth.addPoint(p2.x, p2.y);
                            else new_poly_smooth.addPoint(p1.x, p1.y);
                        }
                        else if(I2>0) new_poly_smooth.addPoint(p2.x, p2.y);
                        else if(I1>0) new_poly_smooth.addPoint(p1.x, p1.y);
                    }
                }

                PolygonRoi new_smooth_polygon = new PolygonRoi(new_poly_smooth, Roi.POLYGON);
                new_smooth_polygon.setStrokeColor(Color.GREEN);
                overlay_lines.add(new_smooth_polygon);                            
            }

            //IJ.run("Fit Ellipse");
            double[] x = line_interploation.getX_array();
            double r = x[median_radius];

            double max_intensity = -1;
            int index_max = -1;
            for(int i=0; i<max_I.size(); i++){
                double t = max_I.get(i);
                if(max_intensity<t){
                    max_intensity = t;
                    index_max = i;
                }
            }

            double sum_r = 0;
            for(Integer i : maximas) sum_r += x[i];

            experiment.setRoi(polygon_smooth);      
            
            measument = new PolygonMeasurement(polygon_smooth);
            measument.median_radius = r;
            measument.mean_radius = sum_r/maximas.size();
            measument.max_intensity = index_max>=0 ? max_intensity : Double.NaN;
            measument.point_maxI = index_max>=0 ? max_Points.get(index_max) :  new Point2D.Double(Double.NaN, Double.NaN); 
            measument.do_compute_all();
            
            if(hull_measument!=null){
                hull_measument.do_compute_all();
                hull_measument.compute_radius();
                r = hull_measument.median_radius;
                hull_measument.compute_sum_intensity(img, 2, r);                
            }
            
            measument.compute_sum_intensity(img, 2, r);

            Point2D.Double centroid = measument.getCentroid();
            Point2D.Double centroid_contour = measument.getContourCentroid();

            table.incrementCounter();
            //table.addValue("Polygon Type", "RAW");        
            table.addValue("channel", experiment.getC());        
            table.addValue("frame", experiment.getT());        
            table.addValue("z slice", experiment.getZ());  
            table.addValue("X", x0);        
            table.addValue("Y", y0);
            table.addValue("Area", measument.getArea());
            table.addValue("Perimeter", measument.getPerimeter());
            table.addValue("Circirularity", measument.getCircirularity());
            table.addValue("X Centroid", centroid.x);
            table.addValue("Y Centroid", centroid.y);
            table.addValue("XM Contour", centroid_contour.x);                                        
            table.addValue("YM Contour", centroid_contour.y);
            table.addValue("Ring Area", measument.getAreaGrowShrink()); 
            table.addValue("Intensity Sum", measument.sum_intensity);                             
            table.addValue("Mean Radius", measument.mean_radius);
            table.addValue("Median Radius", measument.median_radius);  
            if(show_maxima_location){
                table.addValue("MAX Int@Contour", measument.max_intensity); 
                table.addValue("XC@MAX Int", measument.point_maxI.x); 
                table.addValue("YC@MAX Int", measument.point_maxI.y); 
            }
            if(hull_measument!=null){
                Point2D.Double centroid_hull = hull_measument.getCentroid();
                Point2D.Double centroid_contour_hull = hull_measument.getContourCentroid();
                //table.incrementCounter();
                //table.addValue("Polygon Type", "Concave Hull");
                //table.addValue("channel", experiment.getC());        
                //table.addValue("frame", experiment.getT());        
                //table.addValue("z slice", experiment.getZ());   
                //table.addValue("X", x0);        
                //table.addValue("Y", y0);  
                table.addValue("Area-Hull", hull_measument.getArea());
                table.addValue("Perimeter-Hull", hull_measument.getPerimeter());
                table.addValue("Circirularity-Hull", hull_measument.getCircirularity());
                table.addValue("X Centroid-Hull", centroid_hull.x);
                table.addValue("Y Centroid-Hull", centroid_hull.y);
                table.addValue("XM Contour-Hull", centroid_contour_hull.x);                                        
                table.addValue("YM Contour-Hull", centroid_contour_hull.y);
                table.addValue("Ring Area-Hull", hull_measument.getAreaGrowShrink());
                table.addValue("Intensity Sum-Hull", hull_measument.sum_intensity);       
                table.addValue("Mean Radius-Hull", hull_measument.mean_radius);
                table.addValue("Median Radius-Hull", hull_measument.median_radius);                                 

                overlay_lines.add(hull_measument.getPolygonGrow());
                overlay_lines.add(hull_measument.getPolygonShrink());
//                                if(r>2){
//                                    double shrink_scale = (r-2)/r;
//                                    Roi polygon_shrink = RoiScaler.scale(polygon_smooth, shrink_scale , shrink_scale, true);
//                                    polygon_shrink.setStrokeColor(Color.BLUE);
//                                    overlay_lines.add(polygon_shrink);  
            }

            table.show("Polygon Metric");
            //table.addValue("theta(degree)", -moment.theta*180/Math.PI);  

            //double[] centroid = polygon_smooth.getContourCentroid();
            //PointRoi cent = new PointRoi(centroid[0], centroid[1]);

            PointRoi cent = new PointRoi(centroid.x, centroid.y);
            if(hull_measument!=null){
                Point2D.Double centroid_hull = hull_measument.getCentroid();
                cent = new PointRoi(centroid_hull.x, centroid_hull.y);
            }
            
            if(show_maxima_location){
                if(index_max>=0) cent.addPoint(measument.point_maxI.x, measument.point_maxI.y);
            }
            
            cent.setStrokeColor(Color.red);//setFillColor(Color.red);
            overlay_lines.add(cent);                            
        }

        experiment.setOverlay(overlay_lines);


//                        int MAX_steps = Collections.max(steps);
//                        FloatProcessor img = new FloatProcessor(MAX_steps, num_angles);
//                        for(int a=0; a<num_angles; a++){
//                            int step = steps.get(a);
//                            double[] samples=lines_samples[a];
//                            for(int i=0; i<step; i++) img.setf(i, a, (float)(samples[i]));
//                        }
//                        
//                        ImagePlus img_lines = new ImagePlus("lines", img);                        
//                        img_lines.show();
//                        
//                        ImagePlus plots_stack = new ImagePlus("polar lines", stack);                        
//                        plots_stack.show();

}


    protected boolean process(){
        boolean consistent = true;
        Roi sel=experiment.getRoi();
        if(sel != null) {
                if(sel instanceof PointRoi) {
                    PointRoi points = (PointRoi)sel;                    
                    FloatPolygon po = points.getFloatPolygon();
                    if(po.npoints==1){
                        //line_interploation.wide = (int)Prefs.get("line.interpolation.width", 0);
                        //line_interploation.oversampling = (int)Prefs.get("line.interpolation.oversampling", 0);
                        loadPreference();
                        
                        double x0=po.xpoints[0]; 
                        double y0=po.ypoints[0];
                        
                        process(x0, y0);


                } else {
                        consistent=false;
                        IJ.showMessage("no single point selection");
                }
            }else {
                    consistent=false;
                    IJ.showMessage("no point selection");
            }
        } else {
                consistent=false;
                IJ.showMessage("no selection");
        }
        return consistent;
    }
    
    int search_first_local_maxmia(double[] data, double threshold){
            int maxima = -1;
            
            double t = data[0];
            double next = data[1];            
            if(t>threshold){
                if(t>next) maxima=0;
            }
                        
            for(int i=1; i<data.length-1; i++){
                    t = data[i];
                    double last = data[i-1];
                    next = data[i+1];
                    if(t>threshold && t>last){
                        if(t>=next){			
                            maxima = i;
                            break;
                        }                        
                    }
            }
            
            return maxima;
    }
    
//    int search_first_local_maxmia(double[] data, double threshold){
//            int maxima = -1;
//            
//            double t = data[0];
//            double next = data[1];
//            int k=1;
//            if(t>threshold){
//                if(t>next) maxima = 0;
//                else if(t==next){                    
//                    for(k=2; k<data.length; k++){
//                        next = data[k];
//                        if(t!=next){
//                            //if(next<t) maxima = k/2;
//                            break;
//                        }
//                    }
//                }
//            }
//                        
//            for(int i=k; i<data.length-1; i++){
//                    t = data[i];
//                    double last = data[i-1];
//                    next = data[i+1];
//                    if(t>threshold && t>last){
//                        if(t>next){			
//                            maxima = i;
//                            break;
//                        }
//                        else if(t==next){
//                            for(k=i+2; k<data.length; k++){
//                                next = data[k];
//                                if(t!=next){
//                                    if(next<t) maxima = (i+k)/2;
//                                    i = k;
//                                    break;
//                                }
//                            }
//                        }
//                    }
//            }
//            
//            if(maxima<0){
//                if(next>threshold && next>=t) maxima = data.length-1;
//            }
//            
//            return maxima;
//    }
    
    int search_first_local_maxmia(double[] data){
            int maxima = -1;
            int size = data.length;
            double t = data[0];
            double next = data[1];            
            if(t>=next){                
                int i;
                for(i=1; i<size; i++){
                    if(t<data[i]) break;                                        
                }
                if(i==size) return 0;                
            }            
                        
            for(int i=1; i<size-1; i++){
                    t = data[i];
                    double last = data[i-1];
                    next = data[i+1];
                    if(t>last){
                        if(t>=next){			
                            maxima = i;
                            break;
                        }                        
                    }
            }
            
//            if(maxima<0){
//                if(next>=t) maxima = size-1;
//            }
            
            return maxima;
    }
    
    int search_nearest_maxmia(double[] data, int radius){
            int maxima = -1;        
            int min_dis = -1;
            
            int size = data.length;
            double t = data[0];
            double next = data[1];            
            if(t>=next){                
                maxima = 0;
                min_dis = radius;                 
            }                        
            
            for(int i=1; i<size-1; i++){
                t = data[i];
                double last = data[i-1];
                next = data[i+1];
                if(t>=last && t>=next){                        	                            
                    int dis = Math.abs(i-radius);
                    if(min_dis<0 || dis<min_dis){
                        maxima = i;
                        min_dis = dis;
                    }
                }
            }
            
            return maxima;
    }
    
        int search_nearest_maxmia(double[] data, int radius, double threshold){
            int maxima = -1;        
            int min_dis = -1;
            
            int size = data.length;
            double t = data[0];
            double next = data[1];            
            if(t>threshold && t>=next){                
                maxima = 0;
                min_dis = radius;                 
            }                        
            
            for(int i=1; i<size-1; i++){
                t = data[i];
                double last = data[i-1];
                next = data[i+1];
                if(t>threshold && t>=last && t>=next){                        	                            
                    int dis = Math.abs(i-radius);
                    if(min_dis<0 || dis<min_dis){
                        maxima = i;
                        min_dis = dis;
                    }
                }
            }
            
            //check the radius value
            t=data[radius];
            if(t>threshold) {
                if(maxima<0) maxima = radius;                
                else if(maxima==0 && t>data[0]) maxima = radius;
            }                    
            
            return maxima;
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
            output_text = (int)Prefs.get("polar.line.outputtext", 0)>0;
            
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
            gd.addCheckbox("text output?", output_text);
            
            gd.showDialog();
            if (gd.wasCanceled()) return false;

            int index1 = gd.getNextChoiceIndex();
            experiment = WindowManager.getImage(wList[index1]);
            num_angles=(int)gd.getNextNumber();
            line_length=(int)gd.getNextNumber();
            output_text = gd.getNextBoolean();
            
            if(num_angles<=0) num_angles = 1;
            if(line_length<=0) line_length = 1;
		
            // save key/value pairs
	    Prefs.set("polar.line.num_angles", num_angles);
	    Prefs.set("polar.line.length", line_length);
            Prefs.set("polar.line.outputtext", output_text?1:0);
            
	    // explicitly save the preferences _now_
	    Prefs.savePreferences();	
            return true;
	}
}
