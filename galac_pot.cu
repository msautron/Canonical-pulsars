#include"macro.h"
#include <stdlib.h>
#include<string.h>
#include <stdio.h>
#include"initialize.h"
#include<gsl/gsl_rng.h>
#include <math.h>
#include "birth_pulsars.h"
#include "detection.h"
#include "evolution.h"
#include<gsl/gsl_randist.h>
#include<gsl/gsl_sf_gamma.h>
#include"galac_pot.h"

void distrib_vinit(void *params){ //Give an initial speed to a pulsar

    struct func_params *part= (struct func_params*)params;
    long np;
    double vx,vy,vz;
    double v=-1;
    double cos_theta;double cos_theta_bis;
    double phi;double phi_bis;
    double two_pi=2*M_PI;
    double p_align_or_anti;
    double age_pulsar_yr;
    double alpha;double temp_ang;
    double deg_var=0.001;double deg_var2=0.001;double deg_var3=0.001;double deg_var4=0.001;
    double p_n;double p_s;
    double norm_nmu,norm_nn,norm_ns;
    double norm_nom;
    const double yr_sec=365*24*3600;

    for(np=0;np<part->Npulsars;np++){
       
       age_pulsar_yr    =  part->age_pulsar[np]/yr_sec;
       if (age_pulsar_yr<3*1e6) part->sigma_v=part->v_young;
       else part->sigma_v=part->v_old;

       //Computation of the velocity if we ignore the fact that pulsars are going in the same direction as the rotation axis when they are born
       /*vx = gsl_ran_gaussian_ziggurat(part->r, part->sigma_v); //km/s
       vy = gsl_ran_gaussian_ziggurat(part->r, part->sigma_v);
       vz = gsl_ran_gaussian_ziggurat(part->r, part->sigma_v);*/

       //Computation of the velocity if we do not ignore the fact above 
       cos_theta   =  2*gsl_rng_uniform(part->r)-1;
       phi         =  two_pi*gsl_rng_uniform(part->r);
       part->n_omega_x[np]=sqrt(1-sq(cos_theta))*cos(phi);
       part->n_omega_y[np]=sqrt(1-sq(cos_theta))*sin(phi);
       part->n_omega_z[np]=cos_theta;
       norm_nom=sqrt(sq(part->n_omega_x[np])+sq(part->n_omega_y[np])+sq(part->n_omega_z[np]));
       part->n_omega_x[np]=part->n_omega_x[np]/norm_nom;
       part->n_omega_y[np]=part->n_omega_y[np]/norm_nom;
       part->n_omega_z[np]=part->n_omega_z[np]/norm_nom;
       //Computation of n_mu
       part->ex[np]=cos_theta*cos(phi);
       part->ey[np]=cos_theta*sin(phi);
       part->ez[np]=-sqrt(1-sq(cos_theta));
       if (part->alpha[np]<=M_PI/2) alpha=part->alpha[np]; // just to make it easier to read
       else if (part->alpha[np]>M_PI/2) alpha=M_PI-part->alpha[np];
       part->n_mu_x[np]=cos(alpha)*part->n_omega_x[np]+sin(alpha)*part->ex[np];
       part->n_mu_y[np]=cos(alpha)*part->n_omega_y[np]+sin(alpha)*part->ey[np];
       part->n_mu_z[np]=cos(alpha)*part->n_omega_z[np]+sin(alpha)*part->ez[np];
       norm_nmu=sqrt(sq(part->n_mu_x[np])+sq(part->n_mu_y[np])+sq(part->n_mu_z[np]));
       part->n_mu_x[np]=part->n_mu_x[np]/norm_nmu;
       part->n_mu_y[np]=part->n_mu_y[np]/norm_nmu;
       part->n_mu_z[np]=part->n_mu_z[np]/norm_nmu;
       //Computation of vector f, orthogonal to both e and n_omega
       part->f_x[np]=part->n_omega_y[np]*part->ez[np]-part->n_omega_z[np]*part->ey[np];
       part->f_y[np]=part->n_omega_z[np]*part->ex[np]-part->n_omega_x[np]*part->ez[np];
       part->f_z[np]=part->n_omega_x[np]*part->ey[np]-part->n_omega_y[np]*part->ex[np];
       //Unit vector for north hotspot -> shifted from the magnetic axis method, chosen area 
       //cos_theta_bis=cos(acos(cos_theta)+(M_PI*deg_var/180)*gsl_rng_uniform(part->r)-(M_PI*deg_var*0.5/180));
       p_n=gsl_rng_uniform(part->r);
       if (p_n>=0.5) {temp_ang=min(acos(cos_theta)+(M_PI*deg_var/180),M_PI);cos_theta_bis=cos(temp_ang);}
       else if (p_n<0.5) {temp_ang=max(acos(cos_theta)-(M_PI*deg_var/180),0);cos_theta_bis=cos(temp_ang);}
       part->theta_n[np]=acos(cos_theta_bis);
       p_n=gsl_rng_uniform(part->r);
       //phi_bis=fmod(phi+((M_PI*deg_var/180)*gsl_rng_uniform(part->r)-(M_PI*deg_var*0.5/180)),2.0*M_PI);
       if (p_n>=0.5) {phi_bis=fmod(phi+(M_PI*deg_var2/180),2.0*M_PI);}
       else if (p_n<0.5) {phi_bis=fmod(phi-(M_PI*deg_var2/180),2.0*M_PI);}
       part->phi_n[np]=phi_bis;
       part->n_nx[np]=cos(alpha)*(sqrt(1-sq(cos_theta_bis))*cos(phi_bis))+sin(alpha)*(cos_theta_bis*cos(phi_bis));
       part->n_ny[np]=cos(alpha)*(sqrt(1-sq(cos_theta_bis))*sin(phi_bis))+sin(alpha)*(cos_theta_bis*sin(phi_bis));
       part->n_nz[np]=cos(alpha)*(cos_theta_bis)+sin(alpha)*(-sqrt(1-sq(cos_theta_bis)));
       norm_nn=sqrt(sq(part->n_nx[np])+sq(part->n_ny[np])+sq(part->n_nz[np]));
       part->n_nx[np]=part->n_nx[np]/norm_nn;
       part->n_ny[np]=part->n_ny[np]/norm_nn;
       part->n_nz[np]=part->n_nz[np]/norm_nn;
       //Unit vector for the north hotspot -> random area
       /*cos_theta_bis=  2*gsl_rng_uniform(part->r)-1;part->theta_n[np]=acos(cos_theta_bis);
       phi_bis      =  two_pi*gsl_rng_uniform(part->r);part->phi_n[np]=phi_bis;
       part->n_nx[np]=sqrt(1-sq(cos_theta_bis))*cos(phi_bis);
       part->n_ny[np]=sqrt(1-sq(cos_theta_bis))*sin(phi_bis);
       part->n_nz[np]=cos_theta_bis;*/
       //Unit vector for south hotspot -> shifted from the magnetic axis method, chosen area
       //cos_theta_bis=cos((acos(-cos_theta))+(M_PI*deg_var/180)*gsl_rng_uniform(part->r)-(M_PI*deg_var*0.5/180));
       p_s=gsl_rng_uniform(part->r);
       if (p_s>=0.5) {temp_ang=min(acos(-cos_theta)+(M_PI*deg_var3/180),M_PI);cos_theta_bis=cos(temp_ang);}
       else if (p_s<0.5) {temp_ang=max(acos(-cos_theta)-(M_PI*deg_var3/180),0);cos_theta_bis=cos(temp_ang);}
       part->theta_s[np]=acos(cos_theta_bis);
       //phi_bis=fmod((fmod(phi+M_PI,2.0*M_PI))+((M_PI*deg_var/180)*gsl_rng_uniform(part->r)-(M_PI*deg_var*0.5/180)),2.0*M_PI);
       p_s=gsl_rng_uniform(part->r);
       if (p_s>=0.5) {phi_bis=fmod(phi+M_PI+(M_PI*deg_var4/180),2.0*M_PI);}
       else if (p_s<0.5) {phi_bis=fmod(phi+M_PI-(M_PI*deg_var4/180),2.0*M_PI);}
       part->phi_s[np]=phi_bis;
       part->n_sx[np]=cos(alpha)*(sqrt(1-sq(cos_theta_bis))*cos(phi_bis))+sin(-alpha)*(cos_theta_bis*cos(phi_bis));
       part->n_sy[np]=cos(alpha)*(sqrt(1-sq(cos_theta_bis))*sin(phi_bis))+sin(-alpha)*(cos_theta_bis*sin(phi_bis));
       part->n_sz[np]=cos(alpha)*(cos_theta_bis)+sin(-alpha)*(-sqrt(1-sq(cos_theta_bis)));
       norm_ns=sqrt(sq(part->n_sx[np])+sq(part->n_sy[np])+sq(part->n_sz[np]));
       part->n_sx[np]=part->n_sx[np]/norm_ns;
       part->n_sy[np]=part->n_sy[np]/norm_ns;
       part->n_sz[np]=part->n_sz[np]/norm_ns;
       //Unit vector for the south hotspot -> random area
       /*cos_theta_bis=  2*gsl_rng_uniform(part->r)-1;part->theta_s[np]=acos(cos_theta_bis);
       phi_bis      =  two_pi*gsl_rng_uniform(part->r);part->phi_s[np]=phi_bis;
       part->n_sx[np]=sqrt(1-sq(cos_theta_bis))*cos(phi_bis);
       part->n_sy[np]=sqrt(1-sq(cos_theta_bis))*sin(phi_bis);
       part->n_sz[np]=cos_theta_bis;*/
       //Save angles between hotspots and magnetic axis
       part->mu_hot_ang1[np]=min(acos(part->n_mu_x[np]*part->n_nx[np]+part->n_mu_y[np]*part->n_ny[np]+part->n_mu_z[np]*part->n_nz[np]),acos(-part->n_mu_x[np]*part->n_nx[np]-part->n_mu_y[np]*part->n_ny[np]-part->n_mu_z[np]*part->n_nz[np]));
       part->mu_hot_ang2[np]=min(acos(-part->n_mu_x[np]*part->n_sx[np]-part->n_mu_y[np]*part->n_sy[np]-part->n_mu_z[np]*part->n_sz[np]),acos(part->n_mu_x[np]*part->n_sx[np]+part->n_mu_y[np]*part->n_sy[np]+part->n_mu_z[np]*part->n_sz[np]));
       //Save angles between hotspots and rotation axis
       part->js[np]=min(acos(part->n_sx[np]*(-part->n_omega_x[np])+part->n_sy[np]*(-part->n_omega_y[np])+part->n_sz[np]*(-part->n_omega_z[np])),acos(part->n_sx[np]*part->n_omega_x[np]+part->n_sy[np]*part->n_omega_y[np]+part->n_sz[np]*part->n_omega_z[np]));
       part->jn[np]=min(acos(part->n_nx[np]*part->n_omega_x[np]+part->n_ny[np]*part->n_omega_y[np]+part->n_nz[np]*part->n_omega_z[np]),acos(part->n_nx[np]*(-part->n_omega_x[np])+part->n_ny[np]*(-part->n_omega_y[np])+part->n_nz[np]*(-part->n_omega_z[np])));
       while (v<0){
	       v=sqrt(8.0/M_PI)*part->sigma_v+gsl_ran_gaussian_ziggurat(part->r, part->sigma_v);
       }
       p_align_or_anti=gsl_rng_uniform(part->r);
       if(p_align_or_anti<0.5){
               vx=v*part->n_omega_x[np];
               vy=v*part->n_omega_y[np];
               vz=v*part->n_omega_z[np];
       }
       else if(p_align_or_anti>=0.5){
	       vx=-v*part->n_omega_x[np];
               vy=-v*part->n_omega_y[np];
               vz=-v*part->n_omega_z[np];
       }

       part->vx0[np]=vx;part->vx[np]=vx;
       part->vy0[np]=vy;part->vy[np]=vy;
       part->vz0[np]=vz;part->vz[np]=vz;
       v=-1;

    }
}

void compute_phi_0(void *params){

       struct func_params *part= (struct func_params*)params;
       long np;
       double scal_prod_nf,scal_prod_ne;
       for(np=0;np<part->Npulsars;np++){
           scal_prod_nf=part->f_x[np]*part->nx[np]+part->f_y[np]*part->ny[np]+part->f_z[np]*part->nz[np];
	   scal_prod_ne=part->ex[np]*part->nx[np]+part->ey[np]*part->ny[np]+part->ez[np]*part->nz[np];
           part->phi_0[np]=atan2(scal_prod_nf,scal_prod_ne);
       }

}

/*__device__ double phi_tot(double *gx,double *gy,double *gz,int np){ //Compute the gravitational potential felt by a pulsar

      const double kpc2km=3.0856775807e16;
      double L0=1.0;
      double x=gx[np];double y=gy[np];double z=gz[np];
      double R=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km));double r=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(z*L0*kpc2km));
      double a1=0,b1=0.267*kpc2km,M1=1.02e10*MSUN;
      double a2=4.4*kpc2km,b2=0.308*kpc2km,M2=6.50535e10*MSUN;
      //double rc=6*kpc2km,Mc=5e10*MSUN;
      double Mh=12474*2.325*1e7*MSUN;double ah=7.7*kpc2km;
      double phi;
      double phi_1;
      double phi_2;
      double phi_k;
      double phi_NFW;
      phi_1=-(G_grav*M1)/(sqrt(sq(R)+sq(a1+sqrt(sq(z*L0*kpc2km)+sq(b1)))));
      phi_2=-(G_grav*M2)/(sqrt(sq(R)+sq(a2+sqrt(sq(z*L0*kpc2km)+sq(b2)))));
      phi_NFW=-(G_grav*Mh/(r))*log(1.0+(r/ah));
      phi_k=-(G_grav*4e6*MSUN)/r;
      phi=phi_1+phi_2+phi_NFW+phi_k;
      return phi;

}*/

/*__device__ double tot_energy(double *gx,double *gy,double *gz,double *gvx,double *gvy,double *gvz,int np){ //Compute the sum of Kinetic and potential energy of a pulsar

      double vx,vy,vz;
      double v0=100.0;
      vx=gvx[np]*v0;vy=gvy[np]*v0;vz=gvz[np]*v0;
      double phi=phi_tot(gx,gy,gz,np);
      double E_tot=0.5*(sq(vx)+sq(vy)+sq(vz))+phi;
      return E_tot;

}*/

//Functions that compute the gradient of the different potentials

/*__device__ void phi_1(double *gx,double *gy,double *gz,double phi1[3],int np){ //Potential for the bulge of the Milky Way

       const double kpc2km=3.0856775807e16;
       double a1=0.0,b1=0.267*kpc2km,M1=1.02e10*MSUN;
       double L0=1.0;double v0=100.0;
       double T0=(L0*kpc2km)/v0;
       double x=gx[np];double y=gy[np];double z=gz[np];
       double R=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km));
       double phi1_x=-((G_grav*M1*x)/(pow(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(a1+sqrt(sq(z*L0*kpc2km)+sq(b1))),1.5)))*(sq(T0)/L0);
       double phi1_y=-((G_grav*M1*y)/(pow(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(a1+sqrt(sq(z*L0*kpc2km)+sq(b1))),1.5)))*(sq(T0)/L0);
       double phi1_z=-((G_grav*M1*z)/((pow(sq(R)+sq(a1+sqrt(sq(z*L0*kpc2km)+sq(b1))),1.5)*sqrt(sq(z*L0*kpc2km)+sq(b1)))))*(sq(T0)/L0)*(a1+sqrt(sq(z*L0*kpc2km)+sq(b1)));
       phi1[0]=phi1_x;phi1[1]=phi1_y;phi1[2]=phi1_z;
}*/


/*__device__ void phi_2(double *gx,double *gy,double *gz,double phi2[3],int np){ //Potential for the disk of the Milky Way

       const double kpc2km=3.0856775807e16;
       double a2=4.4*kpc2km,b2=0.308*kpc2km,M2=6.50535e10*MSUN;
       double L0=1.0;double v0=100.0;
       double T0=(L0*kpc2km)/v0;
       double x=gx[np];double y=gy[np];double z=gz[np];
       double R=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km));
       double phi2_x=-((G_grav*M2*x)/(pow(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(a2+sqrt(sq(z*L0*kpc2km)+sq(b2))),1.5)))*(sq(T0)/L0);
       double phi2_y=-((G_grav*M2*y)/(pow(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(a2+sqrt(sq(z*L0*kpc2km)+sq(b2))),1.5)))*(sq(T0)/L0);
       double phi2_z=-((G_grav*M2*z)/((pow(sq(R)+sq(a2+sqrt(sq(z*L0*kpc2km)+sq(b2))),1.5)*sqrt(sq(z*L0*kpc2km)+sq(b2)))))*(sq(T0)/L0)*(a2+sqrt(sq(z*L0*kpc2km)+sq(b2)));
       phi2[0]=phi2_x;phi2[1]=phi2_y;phi2[2]=phi2_z;
}*/

/*void phih(void *params,double phih[3],long np){ //Potential for Dark Matter halo but did not work

       struct func_params *part= (struct func_params*)params;
       const double kpc2km=3.0856775807e16;
       double rc=6*kpc2km,Mc=5e10*MSUN;double L0=1.0;double v0=100.0;
       double T0=(L0*kpc2km)/v0;
       double x=part->x[np];double y=part->y[np];double z=part->z[np];
       double r=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(z*L0*kpc2km));
       double phih_x=-((G_grav*Mc/rc)*((x/(sq(rc)+sq(r)))-((rc/(sq(r)*r))*atan(r/rc)*x)+(x/sq(r))*(1/(1+sq(r/rc)))))*(sq(T0)/L0);
       double phih_y=-((G_grav*Mc/rc)*((y/(sq(rc)+sq(r)))-((rc/(sq(r)*r))*atan(r/rc)*y)+(y/sq(r))*(1/(1+sq(r/rc)))))*(sq(T0)/L0);
       double phih_z=-((G_grav*Mc/rc)*((z/(sq(rc)+sq(r)))-((rc/(sq(r)*r))*atan(r/rc)*z)+(z/sq(r))*(1/(1+sq(r/rc)))))*(sq(T0)/L0);
       phih[0]=phih_x;phih[1]=phih_y;phih[2]=phih_z;

}*/

/*__device__ void phi_NFW(double *gx,double *gy,double *gz,double phi_NFW[3],int np){ //Potential for the dark matter halo of the galaxy 

        const double kpc2km=3.0856775807e16;
        double Mh=12474*2.325*1e7*MSUN;double ah=7.7*kpc2km;double L0=1.0;double v0=100.0;
        double T0=(L0*kpc2km)/v0;
        double x=gx[np];double y=gy[np];double z=gz[np];
        double r=sqrt(sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(z*L0*kpc2km));
        double phi_x=-(G_grav*Mh*x/(sq(r)))*(((1.0/r)*log(1.0+(r/ah)))-(1.0/(ah+r)))*(sq(T0)/L0);
        double phi_y=-(G_grav*Mh*y/(sq(r)))*(((1.0/r)*log(1.0+(r/ah)))-(1.0/(ah+r)))*(sq(T0)/L0);
        double phi_z=-(G_grav*Mh*z/(sq(r)))*(((1.0/r)*log(1.0+(r/ah)))-(1.0/(ah+r)))*(sq(T0)/L0);
        phi_NFW[0]=phi_x;phi_NFW[1]=phi_y;phi_NFW[2]=phi_z;

}*/

/*__device__ void phi_kepler(double *gx,double *gy,double *gz,double phi_k[3],int np){ //Potential for the supermassive black hole at the center of the Milky Way

        const double kpc2km=3.0856775807e16;
        double Mc=4e6*MSUN;double L0=1.0;double v0=100.0;
        double T0=(L0*kpc2km)/v0;
        double x=gx[np];double y=gy[np];double z=gz[np];
        double r_2=sq(x*L0*kpc2km)+sq(y*L0*kpc2km)+sq(z*L0*kpc2km);
        double phi_x=-(G_grav*Mc*x*sq(T0))/(pow(r_2,1.5)*L0);
        double phi_y=-(G_grav*Mc*y*sq(T0))/(pow(r_2,1.5)*L0);
        double phi_z=-(G_grav*Mc*z*sq(T0))/(pow(r_2,1.5)*L0);
        phi_k[0]=phi_x;phi_k[1]=phi_y;phi_k[2]=phi_z;

}*/

/*void evol_galac_pot_verlet(void *params){ //Verlet integration scheme

    struct func_params *part= (struct func_params*)params;
    const double kpc2km=3.0856775807e16;
    const double yr_sec=365*24*3600;long np;
    double L0=1.0;double v0=100.0;
    double T0=(L0*kpc2km)/v0;
    double step=1e4*yr_sec;
    double step_wd=step/T0;
    double step_fshift=step_wd*0.5;
    FILE *file=NULL;
    file=fopen("x_y_err_verlet.txt","w+");
    for(np=0;np<part->Npulsars;np++){

       part->x[np]=part->x[np]/L0;part->y[np]=part->y[np]/L0;part->z[np]=part->z[np]/L0;
       part->vx[np]=part->vx[np]/v0;part->vy[np]=part->vy[np]/v0;part->vz[np]=part->vz[np]/v0;

       double E0=tot_energy(part,np);
       for(double t=TMILKY*yr_sec-part->age_pulsar[np];t<TMILKY*yr_sec;t+=step){

         //double gphih[3];
	 double gphi_1[3],gphi_2[3];
	 double gphi_NFW[3];
         double grad_phi[3];
	 int i;

	 //Computation of the gradient with the space coordinates
         phi_1(part,gphi_1,np);phi_2(part,gphi_2,np);phi_NFW(part,gphi_NFW,np);//phih(part,gphih,np);//phi_kepler(pos,gphi_k);
         for(i=0;i<3;i++){

              grad_phi[i]=gphi_1[i]+gphi_NFW[i]+gphi_2[i];//gphi_k[i];

         }

	 //First shift of the velocities
	 part->vx[np]+=grad_phi[0]*step_fshift;
	 part->vy[np]+=grad_phi[1]*step_fshift;
	 part->vz[np]+=grad_phi[2]*step_fshift;

	 //First shift of the coordinates
         part->x[np]+=part->vx[np]*step_wd;
         part->y[np]+=part->vy[np]*step_wd;
         part->z[np]+=part->vz[np]*step_wd;

	 //Computation of the gradient with the space coordinates
         phi_1(part,gphi_1,np);phi_2(part,gphi_2,np);phi_NFW(part,gphi_NFW,np);//phih(part,gphih,np);//phi_kepler(pos,gphi_k);
         for(i=0;i<3;i++){

              grad_phi[i]=gphi_1[i]+gphi_NFW[i]+gphi_2[i];//gphi_k[i];

         }

	 //Second shift of the velocities 
	 part->vx[np]+=grad_phi[0]*step_fshift;
         part->vy[np]+=grad_phi[1]*step_fshift;
         part->vz[np]+=grad_phi[2]*step_fshift;


       }

     double Ef=tot_energy(part,np);
     part->x[np]=part->x[np]*L0;part->y[np]=part->y[np]*L0;part->z[np]=part->z[np]*L0;
     part->vx[np]=part->vx[np]*v0;part->vy[np]=part->vy[np]*v0;part->vz[np]=part->vz[np]*v0;

     part->x_s[np]= part->x[np]; // shift center of the Galaxy to the Sun
     part->y_s[np]= part->y[np]-8.5;
     part->z_s[np]= part->z[np]-0.015;
     part->dist[np]= sqrt(sq(part->x_s[np])+sq(part->y_s[np])+sq(part->z_s[np]));

     part->err_rel_g[np]=fabs((E0-Ef)/E0)*100;
     fprintf(file,"%e|%e|%e|\n",part->x_s[np],part->y_s[np],part->err_rel_g[np]);

    }
    
  fclose(file);

}*/

/*__global__ void evol_galac_PEFRL(void *params,double *gx,double *gy,double *gz, double *gvx,double *gvy,double *gvz,double *gage_pulsar){ //PEFRL integration scheme

    struct func_params *part= (struct func_params*)params;
    double RAD = 180/M_PI;double gbr;double glr;
    const double yr_sec=365*24*3600;long np;
    double step;
    //FILE *file=NULL;
    const double kpc2km=3.0856775807e16;
    double L0=1.0;double v0=100.0;
    double T0=(L0*kpc2km)/v0;
    //double step_wd=step/T0;
    double step_wd;
    double xsi=0.1786178958448091;double lambda=-0.2123418310626054;
    double chi=-0.6626458266981849e-01;
    int idx=threadIdx.x+blockIdx.x*NTHREAD;
    int size=part->Npulsars/(NBLOCK*NTHREAD);
    //file=fopen("x_y_err_PEFRL.txt","w+");
    for(np=idx;np<idx+size;np++){

       //Copy of the cpu values to the gpu for computation 
       index_gpu=np-idx;
       gx[index_gpu]=part->x[np];gy[index_gpu]=part->y[np];gz[index_gpu]=part->z[np];gvx[index_gpu]=part->vx[np];gvy[index_gpu]=part->vy[np];gvz[index_gpu]=part->vz[np];gage_pulsar[index_gpu]=part->age_pulsar[np];
       gx[index_gpu]=gx[index_gpu]/L0;gy[index_gpu]=gy[index_gpu]/L0;gz[index_gpu]=gz[index_gpu]/L0;
       gvx[index_gpu]=gvx[index_gpu]/v0;gvy[index_gpu]=gvy[index_gpu]/v0;gvz[index_gpu]=gvz[index_gpu]/v0;

       double E0=tot_energy(gx,gy,gz,gvx,gvy,gvz,index_gpu);
       for(double t=TMILKY*yr_sec-gage_pulsar[index_gpu];t<TMILKY*yr_sec;t+=step){

	 if(gage_pulsar[index_gpu]<=1e2*yr_sec) {step=10*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e2*yr_sec && gage_pulsar[index_gpu]<=1e3*yr_sec) {step=25*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e3*yr_sec && gage_pulsar[index_gpu]<=1e4*yr_sec) {step=5e1*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e4*yr_sec && gage_pulsar[index_gpu]<=1e5*yr_sec) {step=5e2*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e5*yr_sec && gage_pulsar[index_gpu]<=1e6*yr_sec) {step=2.5e3*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e6*yr_sec && gage_pulsar[index_gpu]<=1e7*yr_sec) {step=2.5e4*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e7*yr_sec && gage_pulsar[index_gpu]<=1e8*yr_sec) {step=1e5*yr_sec;}
	 else if(gage_pulsar[index_gpu]>1e8*yr_sec) {step=1e5*yr_sec;}

	 step_wd=step/T0;

         double gphi_1[3];
         double gphi_2[3];
         double gphi_NFW[3];
         double grad_phi[3];
	 double gphi_k[3];
         int i;

         //First shift of space coordinates
         gx[index_gpu]+=gvx[index_gpu]*step_wd*xsi;
         gy[index_gpu]+=gvy[index_gpu]*step_wd*xsi;
         gz[index_gpu]+=gvz[index_gpu]*step_wd*xsi;

         //Computation of the gradient with the new space coordinates
         phi_1(gx,gy,gz,gphi_1,index_gpu);
         phi_2(gx,gy,gz,gphi_2,index_gpu);
         phi_NFW(gx,gy,gz,gphi_NFW,index_gpu);
	 phi_kepler(gx,gy,gz,gphi_k,index_gpu);
         for(i=0;i<3;i++){

                 grad_phi[i]=gphi_NFW[i]+gphi_1[i]+gphi_2[i]+gphi_k[i];

            }

         //Shift of the velocities
         gvx[index_gpu]+=grad_phi[0]*step_wd*0.5*(1-2*lambda);
         gvy[index_gpu]+=grad_phi[1]*step_wd*0.5*(1-2*lambda);
         gvz[index_gpu]+=grad_phi[2]*step_wd*0.5*(1-2*lambda);

         //second shift of space coordinates
         gx[index_gpu]+=gvx[index_gpu]*step_wd*chi;
         gy[index_gpu]+=gvy[index_gpu]*step_wd*chi;
         gz[index_gpu]+=gvz[index_gpu]*step_wd*chi;

         //Computation of the gradient with the new space coordinates
	 phi_1(gx,gy,gz,gphi_1,index_gpu);
         phi_2(gx,gy,gz,gphi_2,index_gpu);
         phi_NFW(gx,gy,gz,gphi_NFW,index_gpu);
         phi_kepler(gx,gy,gz,gphi_k,index_gpu);
         for(i=0;i<3;i++){

                 grad_phi[i]=gphi_NFW[i]+gphi_1[i]+gphi_2[i]+gphi_k[i];

            }

         //Second shift of velocities
         gvx[index_gpu]+=grad_phi[0]*step_wd*lambda;
         gvy[index_gpu]+=grad_phi[1]*step_wd*lambda;
         gvz[index_gpu]+=grad_phi[2]*step_wd*lambda;

         //third shift of space coordinates
         gx[index_gpu]+=gvx[index_gpu]*step_wd*(1-2*(chi+xsi));
         gy[index_gpu]+=gvy[index_gpu]*step_wd*(1-2*(chi+xsi));
         gz[index_gpu]+=gvz[index_gpu]*step_wd*(1-2*(chi+xsi));

         //Computation of the gradient with the new space coordinates
	 phi_1(gx,gy,gz,gphi_1,index_gpu);
         phi_2(gx,gy,gz,gphi_2,index_gpu);
         phi_NFW(gx,gy,gz,gphi_NFW,index_gpu);
         phi_kepler(gx,gy,gz,gphi_k,index_gpu);
         for(i=0;i<3;i++){

                 grad_phi[i]=gphi_NFW[i]+gphi_1[i]+gphi_2[i]+gphi_k[i];

            }

         //third shift of velocities
         gvx[index_gpu]+=grad_phi[0]*step_wd*lambda;
         gvy[index_gpu]+=grad_phi[1]*step_wd*lambda;
         gvz[index_gpu]+=grad_phi[2]*step_wd*lambda;

         //fourth shift of space coordinates
         gx[index_gpu]+=gvx[index_gpu]*step_wd*chi;
         gy[index_gpu]+=gvy[index_gpu]*step_wd*chi;
         gz[index_gpu]+=gvz[index_gpu]*step_wd*chi;

         //Computation of the gradient with the new space coordinates
	 phi_1(gx,gy,gz,gphi_1,index_gpu);
         phi_2(gx,gy,gz,gphi_2,index_gpu);
         phi_NFW(gx,gy,gz,gphi_NFW,index_gpu);
         phi_kepler(gx,gy,gz,gphi_k,index_gpu);
         for(i=0;i<3;i++){

                 grad_phi[i]=gphi_NFW[i]+gphi_1[i]+gphi_2[i]+gphi_k[i];

            }

         //fourth shift of velocities
         gvx[index_gpu]+=grad_phi[0]*step_wd*0.5*(1-2*lambda);
         gvy[index_gpu]+=grad_phi[1]*step_wd*0.5*(1-2*lambda);
         gvz[index_gpu]+=grad_phi[2]*step_wd*0.5*(1-2*lambda);

         //final shift space coord
         gx[index_gpu]+=gvx[index_gpu]*step_wd*xsi;
         gy[index_gpu]+=gvy[index_gpu]*step_wd*xsi;
         gz[index_gpu]+=gvz[index_gpu]*step_wd*xsi;
       }

      //Save values in a file + computation energy and error
      double Ef=tot_energy(gx,gy,gz,gvx,gvy,gvz,index_gpu);
      part->err_rel_g[np]=fabs((E0-Ef)/E0)*100;
      gx[index_gpu]=gx[gpu_index]*L0;gy[gpu_index]=gy[gpu_index]*L0;gz[gpu_index]=gz[gpu_index]*L0;
      gvx[gpu_index]=gvx[gpu_index]*v0;gvy[gpu_index]=gvy[gpu_index]*v0;gvz[gpu_index]=gvz[gpu_index]*v0;

      //Copy from GPU to CPU
      part->x[np]= gx[gpu_index];
      part->y[np]= gy[gpu_index];
      part->z[np]= gz[gpu_index];
      part->x_s[np]= gx[gpu_index];
      part->y_s[np]= gy[gpu_index]-8.5;
      part->z_s[np]= gz[gpu_index]-0.015;
      part->vx[np]= gvx[gpu_index]; // shift center of the Galaxy to the Sun
      part->vy[np]= gvy[gpu_index];
      part->vz[np]= gvz[gpu_index];
      part->dist[np]= sqrt(sq(gx[index_gpu])+sq(gy[index_gpu]-8.5)+sq(gz[index_gpu]-0.015));
      double dist=sqrt(sq(gx[index_gpu])+sq(gy[index_gpu]-8.5)+sq(gz[index_gpu]-0.015));
      double r= sqrt(sq(gx[index_gpu])+sq(gy[index_gpu]-8.5));
      if(dist<1e-15){
            gbr=0;
      }else{
            gbr=asin((gz[index_gpu]-0.015)/dist);
           }
      part->gb[np]=gbr*RAD;

      if(r<1e-15){
            glr=0;
                 }
      else{
            if(gx[index_gpu]>=0){
                glr=acos(-(gy[index_gpu]-8.5)/r);
                                }
	    else{
                glr=acos(gy[index_gpu]-8.5/r)+M_PI;
                }
            }

      part->gl[np]=glr*RAD;
      //fprintf(file,"%e|%e|%e|%e|%e|%e|%e|\n",part->x[np],part->y[np],part->z[np],part->err_rel_g[np],part->dist[np],part->gl[np],part->gb[np]);

      
    }
    //fclose(file);
}*/

void send_data(void *params){

     struct func_params *part= (struct func_params*)params;
     long np;
     FILE *file=NULL;
     file=fopen("data_for_py.txt","w+");
     const double kpc2km=3.0856775807e16;
     for(np=0;np<part->Npulsars;np++){

	 double R=sqrt(sq(part->x[np])+sq(part->y[np]));
	 double phi=atan(part->y[np]/part->x[np]);
	 double vr=(part->x[np]*part->vx[np]+part->y[np]*part->vy[np])/(sqrt(sq(part->x[np])+sq(part->y[np])));
	 double vphi=-(1.0/(1+sq(part->y[np]/part->x[np])))*((part->y[np]*(part->vx[np]/kpc2km)/(2.0*sq(part->x[np])))+(part->x[np]*(part->vy[np]/kpc2km)/(2.0*sq(part->y[np]))));
	 fprintf(file,"%e|%e|%e|%e|%e|%e|\n",R,vr,vphi,part->z[np],part->vz[np],phi);
     }
     fclose(file);


}

void nb_orbit(void *params){

	struct func_params *part= (struct func_params*)params;
	long np;
	const double kpc2km=3.0856775807e16;
	const double yr_sec=365*24*3600;
	double Mh=12474*2.325*1e7*MSUN;
	double ah=7.7*kpc2km;
	double r_km;
	double r2_dphi_dr;
	double P_orb;
	for(np=0;np<part->Npulsars;np++){
		r_km=sqrt(sq(part->x0[np])+sq(part->y0[np])+sq(part->z0[np]))*kpc2km;
		r2_dphi_dr=G_grav*Mh*(((1.0/r_km)*log(1.0+r_km/ah))-1.0/(r_km+ah));
		P_orb=(M_PI*2*sqrt(sq(r_km)/r2_dphi_dr))/(yr_sec);
		part->Nb_orb[np]=(part->age_pulsar[np]/yr_sec)/P_orb;
	}
}
