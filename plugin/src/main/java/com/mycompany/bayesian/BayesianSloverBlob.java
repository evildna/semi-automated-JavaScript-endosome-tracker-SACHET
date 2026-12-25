package com.mycompany.bayesian;

import ij.*;
import ij.plugin.*;
import ij.process.*;
import ij.gui.*;
import ij.util.ThreadUtil;
import java.util.ArrayList;

public class BayesianSloverBlob implements PlugIn {

ImagePlus experiment;
ImagePlus psf_ip;

MinimumErrorSolver amp_solver = new MinimumErrorSolver();

    public void run(String arg) { 
        boolean consistent;
        do {
                consistent=true;
                if (!showDialog()) return;
                process();
        } while (!consistent);
    }
        
    public void process(){        
        int num_threads = ThreadUtil.getNbCpus();
        ImageProcessor img = experiment.getProcessor();        
        String img_title = experiment.getShortTitle();
        
        int w = img.getWidth();
        int h = img.getHeight();
        int NN = w*h;
        
        amp_solver.setPSF(psf_ip.getProcessor());  
        amp_solver.MinimumError_AMP(img, num_threads);
        
        if(amp_solver.result!=null){                
            double[] amp_map = amp_solver.result.amp;
            double[] bkg_map = amp_solver.result.bkg;
            double[] err_map = amp_solver.result.err;
            
            ImageProcessor amp_img = wrap_pixels(amp_map, w, h);
            ImagePlus amp_ip = new ImagePlus(img_title+"_amplitute", amp_img);            
            
            ImageProcessor bkg_img = wrap_pixels(bkg_map, w, h);
            ImagePlus bkg_ip = new ImagePlus(img_title+"_background", bkg_img);            
            
            ImageProcessor err_img = wrap_pixels(err_map, w, h);
            ImagePlus err_ip = new ImagePlus(img_title+"_error", err_img);
            
            
            double[] qulity_map = new double[NN];
            for(int i=0; i<NN; i++){
                qulity_map[i] = amp_map[i]/Math.sqrt(1+err_map[i]); 
            }
            
            ImageProcessor qulity_img = wrap_pixels(qulity_map, w, h);
            ImagePlus qulity_ip = new ImagePlus(img_title+"_quality", qulity_img);
            
            amp_ip.show();
            bkg_ip.show();
            err_ip.show();
            qulity_ip.show();        
        }
        //ImageProcessor amp_img = amp_solver.MinimumError_AMP(img, num_threads);
        //ImagePlus amp_ip = new ImagePlus(img_title+"_amplitude", amp_img);
    }
    
    public ImageProcessor wrap_pixels(double[] pixels, int width, int height){
        FloatProcessor fp = new FloatProcessor(width, height);        
        float[] float_pixels = (float[])fp.getPixels();
        int size = width*height;
        for(int k=0; k<size; k++){            
            float_pixels[k] = (float)pixels[k];            
        }
        return fp;
    }
    
    boolean showDialog() {
        int[] wList = WindowManager.getIDList();
        if (wList==null || wList.length<1) {
                IJ.showMessage("Bayesian (Minimum Error)", "image required");
                return false;
        }
        int wlistlen = wList.length;
            
	ArrayList<String> titles_list = new ArrayList<String>();
        ArrayList<String> titles_psf_list = new ArrayList<String>();
	for (int i=0; i<wlistlen; i++) {
		ImagePlus imp = WindowManager.getImage(wList[i]);
		if(imp!=null){
                    String title = imp.getTitle();
                    titles_list.add(title);
                    if(imp.getStackSize()==1) titles_psf_list.add(title);                    
                }
	}

	if(psf_ip==null && titles_psf_list.isEmpty()){
		IJ.showMessage("Bayesian (Minimum Error)", "one kernel image is required");	
		return false;
	}
	
	String titles[] = titles_list.toArray(new String[0]);        
        String titles_psf[] = titles_psf_list.toArray(new String[0]);        
        
        GenericDialog gd = new GenericDialog("Bayesian (Minimum Error)");
        //gd.addMessage("image");
        gd.addChoice("image or time series", titles, titles[0]);
        gd.addChoice("kernel:", titles_psf, titles_psf[0]);
        
        gd.showDialog();
        if (gd.wasCanceled()) return false;

        String choice_name1 = gd.getNextChoice();
        experiment = WindowManager.getImage(choice_name1);
        String choice_name2 = gd.getNextChoice();            
        psf_ip = WindowManager.getImage(choice_name2);            
        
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
		Class<?> clazz = BayesianSloverBlob.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// open the sample file
                IJ.open("I:\\felix\\pillars\\positive_2K_fpsB_C001H001S0001-2.tif");
                IJ.open("I:\\felix\\pillars\\positive_2K_fpsB_C001H001S0001-1_PSF.tif");
		//ImagePlus image = IJ.openImage("I:\\felix\\image_processing_course\\03-imagej_plugins\\t=59_edge_line.tif");
		//image.show();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "");
	}

}

