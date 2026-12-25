/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.lineinterpolate;

import ij.IJ;
import ij.ImagePlus;
import ij.gui.Line;
import ij.measure.Calibration;
import ij.process.ImageProcessor;

/**
 *
 * @author xiaochun
 */
public class LineInterpolate {
    public int oversampling=10;
    public int wide=20;
   
    double pixel_size = Double.NaN;
    int steps = 0;
    double[] samples = null;
    double[] x_array = null;

    public double getPixelSize() {
        return pixel_size;
    }

    public int getSteps() {
        return steps;
    }

    public double[] getSamples() {
        return samples;
    }

    public double[] getX_array() {
        return x_array;
    }
    
    public void print_line(){
        if(!Double.isNaN(pixel_size)) IJ.log("postion(pixel)\t postion(um)\t intensity");
        else IJ.log("postion in pixel\t intensity");
        
        for(int i=0; i<steps; i++) {                
            if(!Double.isNaN(pixel_size)) IJ.log(""+ x_array[i] + "\t " + pixel_size*x_array[i] + "\t " + samples[i]);
            else IJ.log(""+x_array[i] + "\t " + samples[i]);
        }
    }
    
    public void retrive_pixel_size(ImagePlus experiment){
        Calibration cal = experiment.getLocalCalibration();        
        if(cal.scaled()){
            String unit = cal.getUnit();
            double v = cal.pixelWidth;
            if("um".equalsIgnoreCase(unit)) v = v * 1000;
            else if("micron".equalsIgnoreCase(unit)) v = v * 1000;
            else if("mm".equalsIgnoreCase(unit)) v = v*1e6;
            else if(!("nm".equalsIgnoreCase(unit))) v = Double.NaN;
            pixel_size = v/1000;
        }
    }
    
    public void process(ImagePlus experiment, Line line){              
        ImageProcessor ip=experiment.getProcessor();//es.getProcessor(f+1);
        process(ip, line);
//        double x0=line.x1d;
//        double y0=line.y1d;
//        double x1=line.x2d;
//        double y1=line.y2d;
//        double dx=x1-x0; 
//        double dy=y1-y0;
//        double d=Math.sqrt(dx*dx+dy*dy);
//        steps=(int)Math.ceil(d*oversampling)+1;
//        double stepl=d/(steps-1); // longtudinal step
//        double step=1.0/oversampling;
//        int w2=(wide*oversampling+1)/2;
//
//        samples=new double[steps];
//        x_array=new double[steps];
//
//        //int width=experiment.getWidth();
//        //int height=experiment.getHeight();
//        //ImageStack es=experiment.getImageStack();
//        ImageProcessor ip=experiment.getProcessor();//es.getProcessor(f+1);
//
//        double Lx=(dx/d)*stepl; // directional step
//        double Ly=(dy/d)*stepl;
//        double Ox=-(dy/d)*step; // orthogonal step
//        double Oy= (dx/d)*step;
//
//        double acc;
//        for(int i=0; i<steps; i++) {
//                double Xl=x0+i*Lx;
//                double Yl=y0+i*Ly;
//                acc=0.;
//                for(int k=-w2; k<=w2; k++) acc+=ip.getInterpolatedPixel(Xl+Ox*k,Yl+Oy*k);
//                samples[i]=acc/(2*w2+1);
//                x_array[i] = i/(double)oversampling;
//        }
    }
    
    public void process(ImageProcessor ip, Line line){              
        double x0=line.x1d;
        double y0=line.y1d;
        double x1=line.x2d;
        double y1=line.y2d;
        double dx=x1-x0; 
        double dy=y1-y0;
        double d=Math.sqrt(dx*dx+dy*dy);
        steps=(int)Math.ceil(d*oversampling)+1;
        double stepl=d/(steps-1); // longtudinal step
        double step=1.0/oversampling;
        int w2=(wide*oversampling+1)/2;

        samples=new double[steps];
        x_array=new double[steps];

        double Lx=(dx/d)*stepl; // directional step
        double Ly=(dy/d)*stepl;
        double Ox=-(dy/d)*step; // orthogonal step
        double Oy= (dx/d)*step;

        double acc;
        for(int i=0; i<steps; i++) {
                double Xl=x0+i*Lx;
                double Yl=y0+i*Ly;
                acc=0.;
                for(int k=-w2; k<=w2; k++) acc+=ip.getInterpolatedPixel(Xl+Ox*k,Yl+Oy*k);
                samples[i]=acc/(2*w2+1);
                x_array[i] = i/(double)oversampling;
        }
    } 
}
