package com.mycompany.gui;

import com.mycompany.bayesian.BayesianSlover;
import com.mycompany.bayesian.BayesianSloverBlob;
import com.mycompany.bayesian.BayesianSloverCircle;
import com.mycompany.lineinterpolate.PolarLines;
import com.mycompany.lineinterpolate.line_interpolate;
import com.mycompany.momentmetric.Moment_Metric;
import com.mycompany.momentmetric.PointCenroidMetric;

import ij.*;
import ij.gui.GUI;
import ij.plugin.PlugIn;
import ij.plugin.frame.PlugInFrame;
import java.awt.Button;
import java.awt.Checkbox;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.Panel;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;
import java.awt.event.ItemEvent;
import java.awt.event.ItemListener;
import javax.swing.SwingUtilities;

public class Demo_Plugins_Main_Frame extends PlugInFrame implements PlugIn, ItemListener, ActionListener {        
        int frame_width = 300;
        int frame_height = 200;
        
        Button demo0, demo1, demo2, demo3, demo4;
        Checkbox show_settings_demo;
        
        PointCenroidMetric point_centroid = new PointCenroidMetric(); 
        line_interpolate line = new line_interpolate();
        //BayesianSlover bayesian = new BayesianSlover();
        BayesianSloverBlob bayesian = new BayesianSloverBlob();
        //BayesianSloverCircle bayesian = new BayesianSloverCircle();
        
        Moment_Metric moment = new Moment_Metric();   
        PolarLines polar = new PolarLines();
        
	public Demo_Plugins_Main_Frame() {
		super("Demo Plugins");          
                WindowManager.addWindow(this);
                this.setSize(frame_width,frame_height);
                
                Panel panel = new Panel();
                                
                panel.setLayout(new GridBagLayout());
                GridBagConstraints gbc = new GridBagConstraints();                
                
                demo0 = new Button(" Point ");
		demo0.addActionListener(this);                
                panel.add(demo0, gbc);
                
                demo1 = new Button(" Line ");
		demo1.addActionListener(this);                
                panel.add(demo1, gbc);
                                
		demo2 = new Button("Model Match");
		demo2.addActionListener(this);
		panel.add(demo2, gbc);                
                
                demo3 = new Button("Moments");
		demo3.addActionListener(this);		                
                panel.add(demo3, gbc);
                
                demo4 = new Button(" Polar ");
		demo4.addActionListener(this);		                
                panel.add(demo4, gbc);
                
                show_settings_demo = new Checkbox("Show settings", true);                
                panel.add(show_settings_demo, gbc);
                
		this.add("Center", panel);
                GUI.center(this);
		this.pack();
                this.setVisible(true);
                
	}
	
	public void run(String arg) {
		
		
	}
        
	public static void main(String[] args) {
		// set the plugins.dir property to make the plugin appear in the Plugins menu
		Class<?> clazz = Demo_Plugins_Main_Frame.class;
		String url = clazz.getResource("/" + clazz.getName().replace('.', '/') + ".class").toString();
		String pluginsDir = url.substring("file:".length(), url.length() - clazz.getName().length() - ".class".length());
		System.setProperty("plugins.dir", pluginsDir);

		// start ImageJ
		new ImageJ();

		// run the plugin
		IJ.runPlugIn(clazz.getName(), "");
	}

    @Override
    public void itemStateChanged(ItemEvent ie) {
        
    }

    @Override
    public void actionPerformed(ActionEvent e) {
        try {
            if (e.getSource()==demo0){
                SwingUtilities.invokeLater(new Runnable() {
                    @Override public void run() {
                        if(show_settings_demo.getState()) point_centroid.run("");
                        else{
                            if(WindowManager.getImageCount()>0){
                                point_centroid.process(IJ.getImage());
                            }
                        }
                    }
                });                
            }
            else if (e.getSource()==demo1){
                SwingUtilities.invokeLater(new Runnable() {
                    @Override public void run() {
                        if(show_settings_demo.getState()) line.run("");
                        else{            
                            if(WindowManager.getImageCount()>0){
                                line.process(IJ.getImage());
                            }
                        }
                    }
                });                
            }
            else if (e.getSource()==demo2){
                SwingUtilities.invokeLater(new Runnable() {
                    @Override public void run() {
                        bayesian.run("");
                    }
                });                         
            }            
            else if (e.getSource()==demo3){
                SwingUtilities.invokeLater(new Runnable() {
                    @Override public void run() {
                        if(show_settings_demo.getState()) moment.run("");
                        else{
                            if(WindowManager.getImageCount()>0){
                                moment.process(IJ.getImage());
                            }
                        }
                    }
                });                        
            }
            else {
                SwingUtilities.invokeLater(new Runnable() {
                    @Override public void run() {
                        if(show_settings_demo.getState()) polar.run("");
                        else{            
                            if(WindowManager.getImageCount()>0){
                                polar.process(IJ.getImage());
                            }
                        }
                    }
                });                
            }
        } catch (Exception ex) {}
    }
}

