/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.lineinterpolate;

import ij.gui.PolygonRoi;
import ij.gui.Roi;
import ij.plugin.RoiScaler;
import ij.process.FloatPolygon;
import ij.process.ImageProcessor;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 *
 * @author xiaochun
 */
public class PolygonMeasurement {
    PolygonRoi polygon;
    FloatPolygon float_ploygon;
    Roi polygon_grow = null;
    Roi polygon_shrink = null;
    int area_intensity = 0;    
    
    boolean perimeter_computed = false;
    boolean area_computed = false;
    boolean cicirularity_computed = false;
    
    boolean centroid_computed = false;
    boolean contour_centroid_computed = false;
    
    public PolygonMeasurement(PolygonRoi polygon) {
        this.polygon = polygon;
        float_ploygon = polygon.getFloatPolygon();
    }
        
    double perimeter;
    double area;
    double cicirularity;
        
    Point2D.Double contour_centroid;
    Point2D.Double centroid;
    
    public double max_intensity;
    public Point2D.Double point_maxI;    
    
    public double mean_radius;
    public double median_radius;
    
    public double sum_intensity;
        
    public PolygonRoi getPolygon(){
        return polygon;
    }
    
    public double getArea(){      
        if(!area_computed){
            area = MeasurementSubPixel.computePolygonArea(float_ploygon);        
            area_computed = true;
        }        
        return area;
    }
    
    public double getPerimeter(){
        if(!perimeter_computed){
            perimeter = MeasurementSubPixel.computePolygonPerimeter(float_ploygon);  //polygon.getLength();
            perimeter_computed = true;
        }
        return perimeter;
    }
    
    public double getCircirularity(){
        if(!cicirularity_computed){
            getArea();
            getPerimeter();
            cicirularity = MeasurementSubPixel.computeCircularity(area, perimeter);
            cicirularity_computed = true;
        }
        return cicirularity;
    }
    
    public Point2D.Double getCentroid(){
        if(!centroid_computed){
            centroid = MeasurementSubPixel.computePolygonCentroid(float_ploygon);
            centroid_computed = true;
        }        
        return centroid;
    }
    
    public Point2D.Double getContourCentroid(){
        if(!contour_centroid_computed){
            double[] p = polygon.getContourCentroid();
            contour_centroid = new Point2D.Double(p[0], p[1]);
            contour_centroid_computed = true;
        }        
        return contour_centroid;
    }

    public Roi getPolygonGrow() {
        return polygon_grow;
    }

    public Roi getPolygonShrink() {
        return polygon_shrink;
    }

    public int getAreaGrowShrink() {
        return area_intensity;
    }
    
    public void compute_radius(){
        getCentroid();
        //polygon.getInterpolatedPolygon();
        Point2D.Double[] polars = MeasurementSubPixel.computePolarCoordinates(polygon.getInterpolatedPolygon(), centroid);
        List<Double> radius = new ArrayList();
        double sum = 0;
        for(Point2D.Double p : polars){
            radius.add(p.x);
            sum += p.x;
        }
        
        mean_radius = Double.NaN;
        median_radius = Double.NaN;
        
        int n = polars.length;
        if(n > 0) {
            mean_radius = sum/n;
            Collections.sort(radius);
            median_radius = radius.get(n/2);
        }
    }
    
    public void compute_sum_intensity(ImageProcessor ip, double dr, double r){
        double grow_scale = (r+dr)/r;
        polygon_grow = RoiScaler.scale(polygon, grow_scale , grow_scale, true);
        
        Rectangle2D.Double rect = polygon_grow.getFloatBounds();
        int minx = (int)Math.floor(rect.x);
        int miny = (int)Math.floor(rect.y);
        int maxx = (int)Math.ceil(rect.x + rect.width);
        int maxy = (int)Math.ceil(rect.y + rect.height);
        minx = Math.max(minx, 0);
        miny = Math.max(miny, 0);
        maxx = Math.min(maxx, ip.getWidth()-1);
        maxy = Math.min(maxy, ip.getHeight()-1);
        double intensity = 0;
        polygon_shrink = null;
        area_intensity = 0;
        if(r>dr){            
            double shrink_scale = (r-dr)/r;
            polygon_shrink = RoiScaler.scale(polygon, shrink_scale , shrink_scale, true); 
            for(int x = minx; x<=maxx; x++){
                for(int y = miny; y<=maxy; y++){
                    double t = ip.getf(x, y);
                    if(t>0 && polygon_grow.contains(x, y) && !polygon_shrink.contains(x, y)){
                        intensity += t;
                        area_intensity++;
                    }
                }
            }
        }
        else{
            for(int x = minx; x<=maxx; x++){
                for(int y = miny; y<=maxy; y++){
                    double t = ip.getf(x, y);
                    if(t>0 && polygon_grow.contains(x, y)){
                        intensity += t;
                        area_intensity++;
                    }
                }
            }
        }
        //ip.setThreshold(0, Double.MAX_VALUE, ImageProcessor.NO_LUT_UPDATE);
        //ip.setRoi(region);
        //int option = ImageStatistics.AREA | ImageStatistics.MEAN;
        //ImageStatistics stat = ImageStatistics.getStatistics(ip, option , null);
        //double intensity = stat1.area*stat1.mean;        
        //sum_intensity = stat.area*stat.mean;//intensity;
        sum_intensity = intensity;
    }
    
    public double compute_sum_intensity(ImageProcessor ip){
        Rectangle2D.Double rect = polygon_grow.getFloatBounds();
        int minx = (int)Math.floor(rect.x);
        int miny = (int)Math.floor(rect.y);
        int maxx = (int)Math.ceil(rect.x + rect.width);
        int maxy = (int)Math.ceil(rect.y + rect.height);
        minx = Math.max(minx, 0);
        miny = Math.max(miny, 0);
        maxx = Math.min(maxx, ip.getWidth()-1);
        maxy = Math.min(maxy, ip.getHeight()-1);
        double intensity = 0;
        area_intensity = 0;
        if(polygon_shrink!=null){            
            for(int x = minx; x<=maxx; x++){
                for(int y = miny; y<=maxy; y++){
                    double t = ip.getf(x, y);
                    if(t>0 && polygon_grow.contains(x, y) && !polygon_shrink.contains(x, y)){
                        intensity += t;
                        area_intensity++;
                    }
                }
            }
        }
        else{
            for(int x = minx; x<=maxx; x++){
                for(int y = miny; y<=maxy; y++){
                    double t = ip.getf(x, y);
                    if(t>0 && polygon_grow.contains(x, y)){
                        intensity += t;
                        area_intensity++;
                    }
                }
            }
        }
        
        sum_intensity = intensity;
        return sum_intensity;
    }
    
    public void do_compute_all(){
        getCircirularity();
        getCentroid();
        getContourCentroid();
    }
}
