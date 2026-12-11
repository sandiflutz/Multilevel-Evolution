#ifndef GLOBALS_H
#define GLOBALS_H
#include<stdbool.h>
#include<assert.h>
#include<stdio.h>
#include<stdlib.h>
#include<string.h>
#include"tools.h"
/************************************************************************************
*                 Defining global constants and macros                              *
*************************************************************************************/
#define NETWORK			                1	            /*0: well-mixed; 1:square lattice; 2: small-world*/

#if (NETWORK==2)//small-world
    #define Psw                         0.01			/*rewiring fraction*/
#endif

//host migration
#if (NETWORK==0)//well-mixed (fixed values)
    #define LONG_RANGE_MIG              0               /*Turn On of Off long-migration events (to increase efficiency)*/   
    #define IS_THERE_MIG                0               /*Turn On of Off host migration events (to increase efficiency)*/   
#else//not the well-mixed
    #define IS_THERE_MIG                1               /*Turn On of Off host migration events (to increase efficiency)*/   
    #define LONG_RANGE_MIG              0               /*Turn On of Off long-migration events (to increase efficiency)*/   
#endif
        
#define MIGRATION_TYPE                  3               /*0:homogeneous throughout the system;1:depends on local crowdedness; 2: depends on host's investment; 3: local crowdedness and host's investment*/
#define Mh                              1.              /*host migration coeficient (>=0.): if Mh=0., there is no host migration*/
#define Plr                             0.              /*fraction of host long-range migrat of choosing a long range migration jump, ignoring migration distance, for host migration*/

#define Rmin			                5			    /*minimum distance for long-range host migration*/
#define Rmh        		                1			    /*host migration distance host in number of steps (1 is for first neighbors)*/
/****/

#define L               	            100			    /*linear system size*/
#define N               	            (L*L)			/*size number of sites*/
#define K_H      		                500			    /*carrying capacity for the host layer*/
#define Gh        		                100			    /*# of microbial generations per host generation (usually 100, but fig2 uses 10, for types=2)*/
#if (NETWORK==0)
        #define VIZ		                N			    /*number of neighbors in the well-mixed*/
#else
        #define VIZ		                4			    /*number of neighbors in the square-lattice: 4 or 8*/
#endif

#define Qlc			                    3			    /*order of the Leinster-Cobbold diversity*/

/*-----microbial layer structure and paramenters-----------------------------*/

#define TYPES           	            101			    /*number of types of microbes ()*/
#define Tpos            	            (TYPES-1)		/*number of positive types of microbes: positively affect host reproduction success*/
#define Tneg            	            (TYPES-(Tpos+1))/*number of negative types of microbes: negatively affect host reproduction success*/

#define Mu0			                    1e-02			/*mutation rate for TYPES=101 (if TYPES!=101, mutation rate is calculated based on this value)*/

#if (TYPES!=101)
	#define Mu        	                ((Mu0*Mu0*1e-4*(TYPES-1.0)*(TYPES-1.0)))	/*mutation rate (default for TYPES=101 is Mu=Mu0=1e-02)*/
#else
	#define Mu		                    Mu0
#endif

#define Theta0     		                1e-06			/*horizontal transmission rate (tab1:1e-06, tab2:1e-05)*/

#if (TYPES!=101)
	#define Theta        	            (Theta0*(TYPES-1.0)/100.0)/*horizontal transmission rate (default for TYPES=101 is Theta=Theta0=1e-06)*/
#else
	#define Theta		                Theta0
#endif
/*****COST*******************************************************************************************************************************************************************/
#define Gamma     		                0.1 		    /*cost for helping when the investment is 1*/

/*-------------------Parameters for cases where there are negative types--------------------------------*/
/*when there are negative types, the cost for positive and negative types can be influenced by the total frequency of the negative types (f⁻): 
 * for negative types: cost Gamma*investiment[type] is multiplied by CRnn0*exp(-CRnn1*d⁻/(1-f⁻)) 
 * for positive types: cost Gamma*investiment[type] is multiplied by CRnp0*exp(-CRnp1*f⁻/(1-f⁻)) */
//cost function for negative types
#define CRnn0                           0.		        /*0.: negative types have no cost 
						                                *1.: cost goes to Gamma*investment[type] when f⁻->0
                                                         *note: investment is negative for negative types and the birth rate has this term (1-cost) which is =(1.+|cost|) for negative types, unless CRnn0<0.
                                                         *->3 general possibilities: 1)CRnn0>0: negatives reproduce faster than neutrals
						                                 * 2) CRnn0=0: negative types reproduce at the same rate as neutrals 
						                                 * 3) CRnn0<0: negative types reproduce slower than neutral*/ 
#define CRnn1           	            1.		        /*for 0., the cost for negative types doesn't depend on f⁻ (it's= Gamma*investment[type]*CRnn0) */ 
//cost reduction for positive types
#define CRnp0           	            1.		        /*0.: positive types have no cost 
						                                *1.: cost goes to Gamma*investment[type] when f⁻->0*/ 
#define CRnp1           	            1.5		        /*for 0., the cost for positive types doesn't depend on f⁻ (it's= Gamma*investment[type]*CRnp0) */ 


/*----------------INITIAL AND BOUNDARY VALUES---------------------------------------------------------------------------------*/

#define Bac0      		                1.		            /*initial bacteria abundance in each host (t=0)*/
#define Bacv      		                1e-03               /*density of vertically transmitted microbes in a new host (tab1:1e-04, tab2:1e-03)*/
#define H0        		                K_H		            /*initial number of hosts*/

/*--boundary parameter values for steady state measures-----*/
#define GAMMAmin                        0.01                /*cost lower limit for measurements*/
#define GAMMAmax                        0.20                /*cost upper limit for measurements*/
#define PlrMin                          0.00                /*Plr lower limit for measurements*/
#define PlrMax                          1.00                /*Plr upper limit for measurements*/
#define MhMin                           1.00                /*Mh lower limit for measurements*/
#define MhMax                           1000.               /*Mh lower limit for measurements*/
/*---------------------Choices Related to the use of specific routines---------------------------------------------------------------------------------------------------------*/
#define CI			                    1		            /*0: system starts with types being randomly distributed with a uniform distribution
						                                     *1 (default): system starts with types being randomly distributed using a normal distribution for the frequencies of each type
                                                             *2: system starts with only the 1 host
                                                             *3: system starts with a low investment central clusters in a system with high investment hosts randomly distributed*/
#define R_CCL                           4		            /*radius for the central cluster in CI=3*/
#define TV			                    1	                /*rule for vertical transmission:
                                                             *0=normal dist. (around parent bac. type freq.) 
                                                             *1=poisson distribuition for the number of times a type of bacteria from the parent host is chosen for the sample passed to the offspring*/
#define SIGMA     		                0.05                /*standart deviation of the trucated normal distribution for the inheritance of helpful microbes*/
#define DISPLAY                         1                   /*0:measures are not displayed on screen during simulations; 1: measures are displayed on screen*/
#define TEST_FILES                      0                   /*Turn it on (=1) to change the name of the output files while testing*/
/*----------------------parameters for measures/sampling and related things---------------------------------------------------------------------------------------------------*/
#define TF			    100000.		                        /*final time*/
#define	Twin			50000.                              /*time window for measurements done over time*/
#define Ttrans			(TF-Twin)	                        /*transient time*/
#define TSAMPLE         10000                               /*sample size for time averages*/


#define FIG_EXT			0                                   /*Extension of the image files that are gonna be used in gnuplot scripts:
                                                             * 0:png (good for creating animations later)
                                                             * 1:eps*/
#define NF			    1000		                        /*number of files for routines that create scripts for images*/
#define NInterv			1		                            /*Ninterv*Dt_ref=time interval between snapshots taken*/
#define SAMPLE			100                                 /*general sample size of measures done within the program (during evolution or number of files produced with raw data)*/
#define EPS			    1e-6
#define NBINSW			100		                            /*number of bins to use in measures involving investment distribution*/
/********************************************************************************************************************************************************************/
/*-------------------------------fixed Parameters-------------------------------------*/
#define Beta      		1.		                            /*microbial base division rate*/
#define Delta     		1.		                            /*microbial competition-related death rates*/
#define K_bac     		(Beta/Delta)	                    /*microbial carrying capacity*/
#define Sb        		1.		                            /*strength of the dependence of hosts births on their microbial content*/
#define Dt_ref    		0.05		                        /*microbial time step*/
#define dth_max    		0.01		                        /*maximum host time step (it has to be <= Dt_ref)*/
#define BSAMPLES  		10		                            /*number of bacteria samples passed from a parent host to its offspring*/
#define MEANinv0  		0.		                            /**/
#define STDinv0   		0.01		                        /**/
/*-------------------------------------------LABELING (do not change anything here!)----------------------------------------------------*/
//square lattice labels
#define UP			    0 		                            /*label of the top neighbor (for the square lattice)*/
#define RIGHT			1 		                            /*label of the right neighbor (for the square lattice)*/
#define DOWN			2 		                            /*label of the bottom neighbor (for the square lattice)*/
#define LEFT			3 		                            /*label of the left neighbor (for the square lattice)*/
#define LeftUp			4 		                            /*label of the neighbor at the left-up diagonal (for the square lattice)*/
#define RightUp			5 		                            /*label of the neighbor at the right-up diagonal (for the square lattice)*/
#define RightDown		6 		                            /*label of the neighbor at the right-down diagonal (for the square lattice)*/
#define LeftDown		7 		                            /*label of the neighbor at the left-down diagonal (for the square lattice)*/
/*--------------MACRO for meaurements related to the dynamics of the system******/
#ifdef AVERINVxT 
	#define TMEAS
#endif
#ifdef SAVE_CONFIG
	#define TMEAS
#endif
#ifdef INV_DIST
	#define TMEAS
#endif
#ifdef NUMHEVENTSxT
	#define TMEAS
#endif
#ifdef CORRxT
	#define TMEAS
#endif
#ifdef DIFBACOMPxT
	#define TMEAS
#endif
#ifdef CLUSTERSxT
	#define TMEAS
#endif
#ifdef CLUSTERS_DISTxT
	#define TMEAS
#endif
#ifdef LCDIVERSxT
	#define TMEAS
#endif
/*--------------MACRO for steady state meaurements--------------------*/
#ifdef AVINVxRH
	#define STEADY_STATE_MEAS
#endif
#ifdef AVINVxGH
	#define STEADY_STATE_MEAS
#endif
#ifdef AVINVxHT
	#define STEADY_STATE_MEAS
#endif
#ifdef AVINVxCOST
	#define STEADY_STATE_MEAS
#endif
#ifdef AVINVxPlr
	#define STEADY_STATE_MEAS
#endif
#ifdef AVINVxMH
	#define STEADY_STATE_MEAS
#endif
#ifdef HostMovXMh
	#define STEADY_STATE_MEAS
#endif
#ifdef RHxMHxAVINV
	#define STEADY_STATE_MEAS
#endif
#ifdef MHxPLRxAVINV
	#define STEADY_STATE_MEAS
#endif
#ifdef COSTxHTxAVINV
	#define STEADY_STATE_MEAS
#endif
/********************************************
*  Struct for System Parameters             *
*********************************************/
typedef struct{
	int kh;
	int gh;
    int rmigh;//host migration distance
	double kbac;//microbial carrying capacity
    double mu;//bacteria mutation rate
    double cost;//cost of helping for an ideal helper bacteria
    double htrans;//horizontal transmission rate
    double mh;//host migration coeficient
	double plr;//long range host migration probability
	double sigma;
	double *inv;
	double *micr;
} SysParams;

typedef struct{
    int sizeE;//maximum number of host events: birth and death to each host (=2*#ofsites in the system)
    double *ratesE;//vector for the host event rates
    double *cprobE;//vector for the cumulative probabilities of each host event
} Event;
typedef struct{
	double dth;//host current timestep
	double saveT;//next time to measure something
	double tinterval;//next time to measure something
    double transtime;//transient time
	double timewindow;//time window to measure something
    double Tf;//final time
    double Tnow;//current time
}SysTimes;
/*******************************************
*  Structs related to Measures             *
*******************************************/
typedef struct{
    int nhosts;//nhosts[]:number of hosts (i=0: all; i=1: only free hosts, i.e. those whith empty neighboring nodes, rho_e>0)
	double averwi;//averwi[]=system average accumulated investment (i=0: over all system; i=1: over free hosts)
	double wsys;//wsys[]=system accumulated investment (i=0: all system; i=1: fraction of system accumulated investment associated to free hosts)
	double allmicr;//allmicr[]:system microbial abundance (i=0: all system; i=1; free hosts only)
	double averhoe;//averhoe[]:system average fraction of empty neighboring nodes in the host comunity (i=0: all hosts; i=1: only free hosts) 
} MainDynAverages;
typedef struct{
	int nta;//number of time measures
	double tnhosts;//nhosts[]:number of hosts (i=0: all; i=1: only free hosts, i.e. those whith empty neighboring nodes, rho_e>0)
	double taverwi;//averwi[]=system average accumulated investment (i=0: over all system; i=1: over free hosts)
	double twsys;//wsys[]=system accumulated investment (i=0: all system; i=1: fraction of system accumulated investment associated to free hosts)
	double tallmicr;//allmicr[]:system microbial abundance (i=0: all system; i=1; free hosts only)
	double taverhoe;//averhoe[]:system average fraction of empty neighboring nodes in the host comunity (i=0: all hosts; i=1: only free hosts) 
} TimeAverages;
typedef struct{
	int numb;
	int numd;
	int nummh;
} EvMeasures;
typedef struct{
    int ninvmig;
	int nummig;
	int timemig;
	double mig_effect_ht;
	double mig_effect_vt;
	double avmig_ht;
	double avmig_vt;
	double *finv_mig;
} MigMeasures;
typedef struct{
	int fnsize;
	char *fname;
	char *fdatapath;
	FILE *file;
} GenFile;
typedef struct{
	int sizeCLF;
	int whichLBF;
	double stateCL;
} ClusterFullID;//identity info of a cluster
/***************************************************
 *            Global Variables                     *
 ***************************************************/
extern int arehostvarsuptodate;
extern int maxcon;
extern int *host;//network index array (which gives the network position of each host and empty node)
extern int **neighbor;//network index array for the neighbors of each node 
extern int *con;//array for the number of neighbor of each node (not necessary for the square lattice)
extern int *inverselisth;
extern int *lb;//vector of cluster labels
extern ClusterFullID *maxclw;//struct for the identity of the cluster with the best investment
extern double *rho_e;//number of empty neighboring nodes over the number of neighboring nodes
extern double *bac;//linearized array for the abundance of each microbial type, j, on each host,i (bac[i*TYPES+j])
extern double *sw;//vector for the unormalized accumulated investment in each host
extern double **costvec;
extern double *averinvdistcl;
extern DynList *listh;
extern DynVec *offcomp;
extern DynVec *avinv;
extern MainDynAverages *mdaver;
extern TimeAverages *taver;
extern SysParams *spar;
extern SysTimes *stime;
extern GenFile *gfile;
extern EvMeasures *meas;
extern DynList *bestwlisth;
extern MigMeasures *migmeas;
#endif
