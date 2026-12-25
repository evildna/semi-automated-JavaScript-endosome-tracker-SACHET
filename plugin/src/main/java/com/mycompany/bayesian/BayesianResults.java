/*
 * To change this license header, choose License Headers in Project Properties.
 * To change this template file, choose Tools | Templates
 * and open the template in the editor.
 */
package com.mycompany.bayesian;

/**
 *
 * @author xiaochun
 */
public class BayesianResults {
    double[] amp;
    double[] bkg;
    double[] err;    

    public BayesianResults(double[] amp, double[] bkg, double[] err) {
        this.amp = amp;
        this.bkg = bkg;
        this.err = err;
    }
    
    
}
