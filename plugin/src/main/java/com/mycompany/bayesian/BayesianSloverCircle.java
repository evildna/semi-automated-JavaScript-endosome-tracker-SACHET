package com.mycompany.bayesian;

import ij.*;
import ij.plugin.*;
import ij.process.*;
import ij.gui.*;
import ij.util.ThreadUtil;
import java.util.ArrayList;
import java.util.List;

public class BayesianSloverCircle implements PlugIn {

private ImagePlus experiment;
protected MinimumErrorSolver amp_solver = new MinimumErrorSolver();

public double sigma = 1.5;
public int scaling_steps = 1;
public double min_radius = 1;
public double max_radius = 20;
    
protected ImageProcessor amp_img;
protected ImageProcessor bkg_img;
protected ImageProcessor err_img;
protected ImageProcessor qulity_img;

    public MinimumErrorSolver getBayesianSolver() {
        return amp_solver;
    }

    public ImageProcessor getAmpImg() {
        return amp_img;
    }

    public ImageProcessor getBkgImg() {
        return bkg_img;
    }

    public ImageProcessor getErrImg() {
        return err_img;
    }

    public ImageProcessor getQulityImg() {
        return qulity_img;
    }

public List<ImageProcessor> psf_images = new ArrayList();
    
    public void run(String arg) { 
        boolean consistent;
        do {
                consistent=true;
                if (!showDialog()) return;
                process(true);
        } while (!consistent);
    }    
        
    public FloatProcessor create_psf_circle(double r0, double sigma, int window_r){
        double sigma2= sigma*sigma*2;
        int width = 2*window_r + 1;
        FloatProcessor img = new FloatProcessor(width, width);

        for(int i=-window_r; i<=window_r; i++){
            for(int j=-window_r; j<=window_r; j++){
                    double r = Math.sqrt(i*i+j*j);		
                    double d = r-r0;
                    img.setf(i+window_r, j+window_r, (float)Math.exp(-d*d/sigma2));
            }
        }        
        return img;
    }
    
    public void create_psf_images(double sigma){
        psf_images.clear();                
        
        if(max_radius>min_radius){
            double step = (max_radius-min_radius)/scaling_steps;
            for(double i=min_radius; i<=max_radius ; i+=step){               
                ImageProcessor img = create_psf_circle(i, sigma, (int)Math.ceil(i+2*sigma));                
                psf_images.add(img);
            }
        }
        else{
            ImageProcessor img = create_psf_circle(min_radius, sigma, (int)Math.ceil(min_radius+2*sigma));                
            psf_images.add(img);
        }
    }
    
    public void process(ImagePlus ip){
        experiment = ip;
        process(false);
    }
    
    public void process(boolean show_results){        
        create_psf_images(sigma);
        
        int num_threads = ThreadUtil.getNbCpus();
        ImageProcessor img = experiment.getProcessor();        
        String img_title = experiment.getShortTitle();
        
        int w = img.getWidth();
        int h = img.getHeight();
        int NN = w*h;
        double[] amp_map = new double[NN];
        double[] bkg_map = new double[NN];
        double[] err_map = new double[NN];
        
        boolean found_first = false;
        int[] min_err_psf_w = new int[NN];
        
        for(ImageProcessor psf : psf_images){            
            amp_solver.setPSF(psf);  
            ImagePlus psf_ip = new ImagePlus("psf" + psf.getWidth(), psf);
            if(show_results){
                IJ.log("----PSF information------");
                IJ.log("    psf width:" + psf.getWidth());
                IJ.log("    psf height:" + psf.getHeight());
            
                psf_ip.show();
            }
            
            amp_solver.MinimumError_AMP(img, num_threads);
            int psf_width = psf.getWidth();
            int psf_size = psf_width*psf_width;
            if(amp_solver.result!=null){                
                if(!found_first){
                    found_first = true;
                    System.arraycopy(amp_solver.result.amp, 0, amp_map, 0, NN);
                    System.arraycopy(amp_solver.result.bkg, 0, bkg_map, 0, NN);
                    System.arraycopy(amp_solver.result.err, 0, err_map, 0, NN);
                    for(int i=0; i<NN; i++){
                        min_err_psf_w[i] = psf_width;
                        err_map[i] /= psf_size;
                    }
                }
                else{
                    double[] amp = amp_solver.result.amp;
                    double[] bkg = amp_solver.result.bkg;
                    double[] err = amp_solver.result.err;
                    
                    for(int i=0; i<NN; i++) {
                        err[i] /= psf_size;
                        if(err[i]<err_map[i]){
                            min_err_psf_w[i] = psf_width;
                            amp_map[i] = amp[i];
                            bkg_map[i] = bkg[i];
                            err_map[i] = err[i];
                        }
                    }
                }
            }
            
        }
        
        if(found_first){
            amp_img = wrap_pixels(amp_map, w, h);
            ImagePlus amp_ip = new ImagePlus(img_title+"_amplitute", amp_img);            
            
            bkg_img = wrap_pixels(bkg_map, w, h);
            ImagePlus bkg_ip = new ImagePlus(img_title+"_background", bkg_img);            
            
            err_img = wrap_pixels(err_map, w, h);
            ImagePlus err_ip = new ImagePlus(img_title+"_error", err_img);
            
            
            double[] qulity_map = new double[NN];
            for(int i=0; i<NN; i++){
                qulity_map[i] = amp_map[i]/Math.sqrt(1+err_map[i]); 
            }
                        
            qulity_img = wrap_pixels(qulity_map, w, h);
            ImagePlus qulity_ip = new ImagePlus(img_title+"_quality", qulity_img);
            
            if(show_results){
                amp_ip.show();
                bkg_ip.show();
                err_ip.show();
                qulity_ip.show();
            }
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
	for (int i=0; i<wlistlen; i++) {
		ImagePlus imp = WindowManager.getImage(wList[i]);
		if(imp!=null){
                    String title = imp.getTitle();
                    titles_list.add(title);                                 
                }
	}

	String titles[] = titles_list.toArray(new String[0]);        
        
        GenericDialog gd = new GenericDialog("Bayesian (Minimum Error)");
        gd.addMessage("image");
        gd.addChoice("image or time series", titles, titles[0]);
        gd.addNumericField("Gaussian sigma:", sigma, 2);
        gd.addNumericField("scale steps:", scaling_steps, 0);
        gd.addNumericField("min radius :", this.min_radius, 0);
        gd.addNumericField("max radius :", this.max_radius, 0);
        
        gd.showDialog();
        if (gd.wasCanceled()) return false;

        String choice_name1 = gd.getNextChoice();
        experiment = WindowManager.getImage(choice_name1);
                
        sigma = gd.getNextNumber();          
        scaling_steps = (int)gd.getNextNumber();
        min_radius = gd.getNextNumber();
        max_radius = gd.getNextNumber();
        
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
		Class<?> clazz = BayesianSloverCircle.class;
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

