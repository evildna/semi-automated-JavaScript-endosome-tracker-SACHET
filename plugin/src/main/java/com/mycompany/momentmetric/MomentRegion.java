/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.momentmetric;

import ij.gui.OvalRoi;
import ij.gui.Roi;
import ij.process.ImageProcessor;
import java.awt.Rectangle;
import java.util.ArrayList;
import java.util.List;

/**
 *
 * @author xiaochun
 */
public class MomentRegion {    
    public Roi region;
    
    public double M00 = 0;
    public double M01 = 0;
    public double M10 = 0;
    
    public double u20 = 0;
    public double u02 = 0;
    public double u11 = 0;
    
    public double xm = 0;
    public double ym = 0;
    public double theta = 0;
    public double seperation = 0;    
    
    public boolean successful = false;

    public MomentRegion(Roi region) {
        this.region = region;
    }
    
    public void setCircleRoi(double x, double y, double radius) {
        double wh = 2*radius;
        this.region = new OvalRoi(x-radius, y-radius, wh, wh);
    }
    
    public void compute_moment(double[] I, int w, int h, double threshold){
        successful = false;
        M00 = M10 = M01 = 0;      
        u20 = u02 = u11 = 0;        
        if(region==null) return;
        
        Rectangle rect =  region.getBounds();
        int x_min = (int)Math.floor(rect.getMinX());
        int x_max = (int)Math.ceil(rect.getMaxX());
        int y_min = (int)Math.floor(rect.getMinY());
        int y_max = (int)Math.ceil(rect.getMaxY());        
        
        List<Integer> index_list = new ArrayList();        
        for (int i = y_min; i <= y_max; i++){
            for (int j = x_min; j <= x_max; j++){
                if (i >= 0 && i < h && j >= 0 && j < w){
                    int p = i * w + j;
                    double t = I[p]-threshold;
                    if(region.contains(j, i) && t>0){
                        index_list.add(p);
                        double x = (double)j;
                        double y = (double)i;                        
                        M00 += t;//Math.pow(x,0)*Math.pow(y,0)*t;
                        M10 += x*t;//Math.pow(x,1)*Math.pow(y,0)*t;
                        M01 += y*t;//Math.pow(x,0)*Math.pow(y,1)*t;
                    }
                }
            }
        } 
        
        if(index_list.isEmpty()) return;
        
        xm = M10 / M00;
        ym = M01 / M00;        
        
        for(Integer p : index_list){
            double x = p%w - xm;
            double y = p/w - ym;
            double t = I[p]-threshold;
            u02 += y*y*t;//Math.pow(x,0)*Math.pow(y,2)*t;
            u20 += x*x*t;//Math.pow(x,2)*Math.pow(y,0)*t;
            u11 += x*y*t;//Math.pow(x,1)*Math.pow(y,1)*t;
        }
        
        u20 = u20/M00;
        u02 = u02/M00;
        u11 = u11/M00;
        
        theta = Math.PI / 2;
        double m = u02 - u20;
        double r2 = Math.sqrt(4 * u11 * u11 + m * m);
        if (Math.abs(u11) > 0) theta = Math.atan((m + r2) / u11 / 2);
        else if (m < 0) theta = 0;        
        seperation = Math.sqrt(r2) * 2;
        
        successful = true;
    }    
    
    public void compute_moment(ImageProcessor ip, double threshold){        
        successful = false;
        M00 = M10 = M01 = 0;      
        u20 = u02 = u11 = 0;        
        if(region==null) return;
        
        int w = ip.getWidth();
        int h = ip.getHeight();
        float[][] pixels = ip.getFloatArray();
        
        List<Integer> index_list = new ArrayList();            
        for (int i=0; i<h; i++){
            for (int j=0; j<w; j++){                
                double t = pixels[j][i];
                if(region.contains(j, i) && t>threshold){
                    int p = i * w + j;
                    index_list.add(p);
                }
            }
        }       
        if(index_list.isEmpty()) return;
        
        for(Integer p : index_list){
            int i = p/w;
            int j = p%w;
            double t = pixels[j][i]-threshold;
            
            double x = j;
            double y = i;
            
            M00 += t;//Math.pow(x,0)*Math.pow(y,0)*t;
            M10 += x*t;//Math.pow(x,1)*Math.pow(y,0)*t;
            M01 += y*t;//Math.pow(x,0)*Math.pow(y,1)*t;                   
        }
        
        xm = M10 / M00;
        ym = M01 / M00;        
        
        for(Integer p : index_list){
            int i = p/w;
            int j = p%w;            
            double t = pixels[j][i]-threshold;            
            
            double x = j - xm;
            double y = i - ym;
            
            u02 += y*y*t;//Math.pow(x,0)*Math.pow(y,2)*t;
            u20 += x*x*t;//Math.pow(x,2)*Math.pow(y,0)*t;
            u11 += x*y*t;//Math.pow(x,1)*Math.pow(y,1)*t;
        }
        
        u20 = u20/M00;
        u02 = u02/M00;
        u11 = u11/M00;
        
        theta = Math.PI / 2;
        double m = u02 - u20;
        double r2 = Math.sqrt(4 * u11 * u11 + m * m);
        if (Math.abs(u11) > 0) theta = Math.atan((m + r2) / u11 / 2);
        else if (m < 0) theta = 0;        
        seperation = Math.sqrt(r2) * 2;
        
        successful = true;
    }    
}
