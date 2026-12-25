package com.mycompany.bayesian;

import ij.*;
import ij.plugin.*;
import ij.process.*;
import ij.gui.*;
import ij.util.ThreadUtil;
import java.awt.Rectangle;
import java.util.ArrayList;
import java.util.List;

public class BayesianSlover implements PlugIn {

ImagePlus experiment;
ImagePlus psf_ip;
MinimumErrorSolver amp_solver = new MinimumErrorSolver();

public int scaling_steps = 1;
public int min_downsampling = 1;
public int max_downsampling = 20;
    
public List<ImageProcessor> psf_images = new ArrayList();
    
    public void run(String arg) { 
        boolean consistent;
        do {
                consistent=true;
                if (!showDialog()) return;
                process();
        } while (!consistent);
    }
    
    public void create_psf_images(ImageProcessor psf){
        int w = psf.getWidth();
        int h = psf.getHeight();
        int m = Math.min(w, h);
        ImageProcessor ip = psf.duplicate();
        psf_images.clear();
        if(w!=h){
            int xc = w/2;
            int yc = h/2;
            int x0 = xc-m/2;
            int y0 = yc-m/2;
            ip.setRoi(new Rectangle(x0,y0,m,m));
            ip.crop();
            w = m;
            h = m;
        }
        
        if(m%2==0){
            if(m>2){
                ImageProcessor img = ip.duplicate();
                img.setInterpolate(true);
                img.setInterpolationMethod(ImageProcessor.BICUBIC);
                ip = img.resize(m-1);
                psf_images.add(ip);
                m = m-1;
                w = m;
                h = m;
            }
        }
        else psf_images.add(ip.duplicate());
        
        int half_width = m/2;
        int psf_counter = 1;
        
        for(int i=min_downsampling; i<=max_downsampling && psf_counter<scaling_steps; i++){
            psf_counter++;
            if(half_width-i>0){
                ImageProcessor img = ip.duplicate();
                img.setInterpolate(true);
                img.setInterpolationMethod(ImageProcessor.BICUBIC);
                psf_images.add(img.resize(m-2*i));
                
            }
            else break;
        }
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
        double step = (max_downsampling-min_downsampling)/scaling_steps;
        for(double i=min_downsampling; i<=max_downsampling ; i+=step){               
            ImageProcessor img = create_psf_circle(i, sigma, (int)Math.ceil(i+2*sigma));                
            psf_images.add(img);
        }
    }
    
    public void process(){        
        create_psf_images(psf_ip.getProcessor());
        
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
            IJ.log("----PSF information------");
            IJ.log("    psf width:" + psf.getWidth());
            IJ.log("    psf height:" + psf.getHeight());
            amp_solver.setPSF(psf);  
            ImagePlus psf_ip = new ImagePlus("psf" + psf.getWidth(), psf);
            psf_ip.show();
            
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
        gd.addMessage("image");
        gd.addChoice("image or time series", titles, titles[0]);
        gd.addChoice("kernel:", titles_psf, titles_psf[0]);
        gd.addNumericField("scale steps:", scaling_steps, 0);
        gd.addNumericField("min downsampling :", this.min_downsampling, 0);
        gd.addNumericField("max downsampling :", this.max_downsampling, 0);
        
        gd.showDialog();
        if (gd.wasCanceled()) return false;

        String choice_name1 = gd.getNextChoice();
        experiment = WindowManager.getImage(choice_name1);
        String choice_name2 = gd.getNextChoice();            
        psf_ip = WindowManager.getImage(choice_name2);            
        scaling_steps = (int)gd.getNextNumber();
        min_downsampling = (int)gd.getNextNumber();
        max_downsampling = (int)gd.getNextNumber();
        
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
		Class<?> clazz = BayesianSlover.class;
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

