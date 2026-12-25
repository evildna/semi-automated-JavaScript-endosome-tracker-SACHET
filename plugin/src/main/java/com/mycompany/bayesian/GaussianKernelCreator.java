/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.bayesian;

import ij.IJ;
import ij.ImageJ;
import ij.ImagePlus;
import ij.Prefs;
import ij.gui.GenericDialog;
import ij.plugin.PlugIn;
import ij.process.FloatProcessor;

/**
 *
 * @author xiaochun
 */
public class GaussianKernelCreator implements PlugIn {

public double sigma = 1;
public int  radius = 2;

    public void run(String arg) { 
        boolean consistent;
        do {
                consistent=true;
                if (!showDialog()) return;
                FloatProcessor psf = MinimumErrorSolver.createGaussianPSF(sigma, radius);
                ImagePlus ip = new ImagePlus("Gaussian_PSF", psf);
                ip.show();
        } while (!consistent);
    }
    
    boolean showDialog() {
        sigma = Prefs.get("bayesian.gaussian.kernel.sigma", sigma);
        radius = (int)Prefs.get("bayesian.gaussian.kernel.half_width", radius);
        
        GenericDialog gd = new GenericDialog("Create Gaussian Kernel");
        gd.addNumericField("sigma:",  sigma, 2, 8, "pixel");
        gd.addNumericField("half_width:", radius, 0, 8, "pixel");
        
        gd.showDialog();
        if (gd.wasCanceled()) return false;

        sigma = gd.getNextNumber();
        radius = (int)gd.getNextNumber();            
        
        if(radius<0){
            IJ.showMessage("warning", "the half width must be larger than 0");
            return false;
        }
        
        Prefs.set("bayesian.gaussian.kernel.sigma", sigma);
        Prefs.set("bayesian.gaussian.kernel.half_width", radius);
            
        // explicitly save the preferences _now_
        Prefs.savePreferences();	
        
        return true;
    }

	void error() {
		IJ.showMessage("Bayesian (Minimum Error)", "an image is required");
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
		Class<?> clazz = GaussianKernelCreator.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "");
	}

}