/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.momentmetric;

import ij.process.ImageProcessor;
import java.awt.Point;
import java.util.ArrayList;
import java.util.List;

/**
 *
 * @author xiaochun
 */
public class CentroidCirle {    
    private double startX = 0;
    private double startY = 0;
    private double radius = 0;
    private double radius2 = 0;
    private BoundRectangle rect = null;
    
    public double M00 = 0;
    public double M01 = 0;
    public double M10 = 0;
    
    public double xm = 0;
    public double ym = 0;
    
    private List<Point> valid_points = new ArrayList(); 
    
    private AreaIntensity area_intensity_startXY = new AreaIntensity();
    private AreaIntensity area_intensity_centroid = new AreaIntensity();
    
//    private int area = 0;
//    private double intensity_sum = 0;
//    private int area_centroid = 0;
//    private double intensity_centroid = 0;
    
    public List<Point> getValidPoints() {
        return valid_points;
    }
    
    public int getAreaSeg(){
        return valid_points.size();
    }
    
    public int getArea() {
        return area_intensity_startXY.area;
    }
    
    public double getIntensity() {
        return area_intensity_startXY.intensity;
    }    
    
    public int getAreaCentroid() {
        return area_intensity_centroid.area;
    }
    
    public double getIntensityCentroid() {
        return area_intensity_centroid.intensity;
    }
    
    public double getIntensitySeg() {
        return M00;
    }
    
    public boolean successful = false;
    
    public CentroidCirle(double x, double y, double radius) {
        this.startX = x;
        this.startY = y;
        this.radius = radius;
        this.radius2 = radius*radius;
        this.rect = creatBoundRect(x, y, radius);
    }
    
//    private BoundRectangle creatBoundRect(){        
//        int x_min = (int)Math.floor(startX-radius);
//        int x_max = (int)Math.ceil(startX+radius);
//        int y_min = (int)Math.floor(startY-radius);
//        int y_max = (int)Math.ceil(startY+radius);        
//        return new BoundRectangle(x_min, y_min, x_max, y_max);
//    }
    
    public static BoundRectangle creatBoundRect(double x, double y, double radius){        
        int x_min = (int)Math.floor(x-radius);
        int x_max = (int)Math.ceil(x+radius);
        int y_min = (int)Math.floor(y-radius);
        int y_max = (int)Math.ceil(y+radius);        
        return new BoundRectangle(x_min, y_min, x_max, y_max);
    }
    
//    public void computeCentroid(double[] I, int w, int h, double threshold){
//        successful = false;
//        M00 = M10 = M01 = 0;  
//        int area = 0;
//        double intensity_sum = 0;
//        
//        valid_points.clear();
//        if(radius<=0) return;        
//        BoundRectangle bound_rect = new BoundRectangle(rect, w, h);
//        for (int i = bound_rect.y_min; i <= bound_rect.y_max; i++){
//            for (int j = bound_rect.x_min; j <= bound_rect.x_max; j++){                                                       
//                if(contains(j, i)){
//                    int p = i * w + j; 
//                    area++;                        
//                    intensity_sum += I[p];
//                    double t = I[p]-threshold;
//                    if(t>0){
//                        valid_points.add(new Point(j, i));
//                        double x = (double)j;
//                        double y = (double)i;                        
//                        M00 += t;//Math.pow(x,0)*Math.pow(y,0)*t;
//                        M10 += x*t;//Math.pow(x,1)*Math.pow(y,0)*t;
//                        M01 += y*t;//Math.pow(x,0)*Math.pow(y,1)*t;
//                    }
//                }                
//            }
//        } 
//        
//        area_intensity_startXY.area = area;
//        area_intensity_startXY.intensity = intensity_sum;
//        
//        if(valid_points.isEmpty()) return;
//        successful = M00>0;
//        
//        xm = M10 / M00;
//        ym = M01 / M00;                
//        
//        if(successful){            
//            if(Math.abs(xm-startX)>0.5 || Math.abs(ym-startY)>0.5){
//                
//            }
//        }        
//    } 
    
    public AreaIntensity computeAreaIntensity(double x, double y, ImageProcessor ip){
        int area = 0;
        double intensity_sum = 0;     
        int w = ip.getWidth();
        int h = ip.getHeight();
        float[][] pixels = ip.getFloatArray();
        BoundRectangle new_rect = creatBoundRect(x, y, radius);
        BoundRectangle bound_rect = new BoundRectangle(new_rect, w, h);
        for (int i=bound_rect.y_min; i<=bound_rect.y_max; i++){
            for (int j=bound_rect.x_min; j<=bound_rect.x_max; j++){  
                if(contains(j, i, x, y)){
                    area++;
                    intensity_sum += pixels[j][i];                    
                }
            }
        }    
        
        return new AreaIntensity(area, intensity_sum);
    } 
    
    public void computeCentroid(ImageProcessor ip, double threshold){        
        successful = false;
        M00 = M10 = M01 = 0;   
        int area = 0;
        double intensity_sum = 0;        
        valid_points.clear();
        
        int w = ip.getWidth();
        int h = ip.getHeight();
        float[][] pixels = ip.getFloatArray();
        
        BoundRectangle bound_rect = new BoundRectangle(rect, w, h);
            
        for (int i=bound_rect.y_min; i<=bound_rect.y_max; i++){
            for (int j=bound_rect.x_min; j<=bound_rect.x_max; j++){  
                if(contains(j, i)){
                    area++;
                    intensity_sum += pixels[j][i];
                    double t = pixels[j][i]-threshold;
                    if(t>0){                    
                        valid_points.add(new Point(j, i));
                        double x = (double)j;
                        double y = (double)i;                        
                        M00 += t;
                        M10 += x*t;
                        M01 += y*t;
                    }
                }
            }
        }       
        
        area_intensity_startXY = new AreaIntensity(area, intensity_sum);
        AreaIntensity.copyto(area_intensity_startXY, area_intensity_centroid);
        
        if(valid_points.isEmpty()) return;
        
        successful = M00>0;
        xm = M10 / M00;
        ym = M01 / M00;        
        
        if(successful){            
            if(Math.abs(xm-startX)>=0.5 || Math.abs(ym-startY)>=0.5){
                area_intensity_centroid = computeAreaIntensity(xm, ym, ip);
            }
        }        
    }    
    
    public boolean contains(int x, int y){
//        double dx = x-startX;
//        double dy = y-startY;
//        double d2 = dx*dx + dy*dy;
//        return (false==(d2>radius2));
        return contains(x, y, startX, startY);
    }
    
    public boolean contains(int x, int y, double refx, double refy){
        double dx = x-refx;
        double dy = y-refy;
        double d2 = dx*dx + dy*dy;
        return (false==(d2>radius2));
    }
}
