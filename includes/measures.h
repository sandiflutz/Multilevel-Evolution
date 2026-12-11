#ifndef MEASURES_H
#define MEASURES_H
/****************************************************************
*     allocate memory for global arrays and structs        	*
*     related to time measuraments. Initialize time 		*
*     measurement parameters					*
****************************************************************/
void allocateMemTM(void);
/************************************************
*       Free Allocated Memory for time          *
*       measurements                            *
*************************************************/
void freeMemTM(void);
/******************************************
*       Open Global Files                 *
*******************************************/
void openFiles_TM(void);
/************************************************
*       Open Global Files:                      *
*       Equilibrium State Measures              *
*************************************************/
void openFiles_ESM(void);
/**********************************************
*               Close Global Files            *
***********************************************/
void closeFiles(void);
/********************************************************************************
*       Sets a Mh scale for equilibrium measurements that varie Mh (host        *
*       migration coefficient)                                                  *
*       -mhvec[] is the vector with the values of Mh used for the measurement   *
*       -idnax is the size of mhvec                                             *
*       -mhmax is the maximum value of Mh used in the mesurements               *
*********************************************************************************/
void setMhScale(int idmax,double mhmax,double *mhvec);
/************************************************************************************************
*       Set the transition times for steady steady measures calculated over the cost paramenter *
*************************************************************************************************/
void createVecCostEqTimes(double ci,double cmax,double dc,double *cost_ttrans,double *cost_twind);
/****************************************************************
*      calculate investment distribution among hosts           *
****************************************************************/
void calcInvDist(double binsize,double *hist_inv);
/****************************************************************************************
 *    calculate and store average investment and its distribution among clusters.       *
 *    (make sure *averwdistcl is initialized before calling this routine for the        *
 *    first time)                                                                       *
 ****************************************************************************************/
void calcAverInvDist(int nbins,double *averwdistcl);
/****************************************************************
*       Calculate the average investment in each cluster,       *
*       the label of the cluster with the highest               *
*       investment and its size. Return the system average      *
*       investment.                                             *
*****************************************************************/
void findHighestInvCluster(int ncl,int *labels,double *wcl,double *clwstats,ClusterFullID *clid);
/********************************************************
*  Find the number of clusters with similar investment  *
*********************************************************/
int findSimilarInvClusters(int numcl,double targetw, double eps, double *wcl);
/**********************************************
*   store the frequency of beneficial         *
*   bacteria in a single host                 *
**********************************************/
void averInvestmentXt(void);
/**************************************
*  snapshot of host network           *
*  The colors indicate the acumulated *
*  investment of each host            *
***************************************/
void save_config(void);
/***********************************************
 * store investment distribution among and     *
 * create a gnuplot script to create graphics  *
 ***********************************************/
void invDistXt(void);
/************************************************************************
*       Stores the following cluster related measures:                  *
*       ->Highest cluster average investment (=best clluster)           *
*       ->Cluster size of the best cluster                              *
*       ->Investment of the largest cluster                             *
*       ->Size of the largest cluster                                   *
*       ->number of clusters                                            *
*       ->average cluster size and related standart deviation           *
*       ->System average investment                                     *
*       ->Number of hosts                                               *
*************************************************************************/
void clustersXt(void);
/********************************************************
*       Stores transient investment distribution among  *
*       clusters:                                       *
*       -> time                                         *
*       -> all possible average investments, <w>        *
*       ->fraction of clusters in each                  *
*         bin (int)(<w>/binsize)                        *
*********************************************************/
void clustersInvDistXt(void);
/***************************************************
*  stores the number of host events per            *
*  microbial time steps                            *
****************************************************/
void numHostEventsPerDtXt(void);
/****************************************************************
*       store spatial correlation for lattice ocupation         *
*       as a function of time and distance                      *
*****************************************************************/
void spatialCorrXt(void);
/************************************************************************
*  Calculating and storing the Leinster-Cobbold diversity for hosts     *
*  investments over time                                                *
*************************************************************************/
void diversityXt(void);

/*------------------------------------STEADY STATE----------------------------------------------------------*/

/****************************************************************
*  Store in @SAMPLE files the average investment                *
*  in the system as a function of the system carrying dilution  *
*****************************************************************/
void averInvXrh(Event *event,Event *mevent);
/************************************************************************
*  Store in @SAMPLE files the average investment                        *
*  in the system as a function of the system number of microbial        *
*  generations per host generations, Gh                                 *
*************************************************************************/
void averInvXgh(Event *event,Event *mevent);
/************************************************************************
*  Store in @SAMPLE files the average investment                        *
*  in the system as a function of the horizontal transmission rate      *
*************************************************************************/
void averInvXht(Event *event,Event *mevent,double htmin,double htmax);
/************************************************************************
*  Store in @SAMPLE files the average investment                        *
*  in the system as a function of the cost factor payed by helpfull     *
*  bacteria                                                             *
*************************************************************************/
void averInvXcost(Event *event,Event *mevent);
/************************************************************************
*  Store in @SAMPLE files the average investment                        *
*  in the system as a function of the fraction of long-range host       *
*  migration                                                            *
*************************************************************************/
void averInvXplr(Event *event,Event *mevent);
/************************************************************************
*  Store in @SAMPLE files the average investment                        *
*  in the system as a function of the host migration coefficient mh     *
*************************************************************************/
void averInvXmh(Event *event,Event *mevent);
/************************************************************************
*               Store heatmap rhXmhX<w>                                 *
*       (cost X horizontal transm. rate X average investment)           *
*************************************************************************/
void costXhtXw(Event *event,Event *mevent);
/****************************************************************************************
*  		Store heatmap rhXmhX<w>asy						                                * 
*  	(Kh/N X host migration rate coefficient X asymptotic average investment)            *
*****************************************************************************************/
void rhXmhXw(Event *event,Event *mevent);
/************************************************************************
*  		Store heatmap mhXplrX<w>asy				                        * 
* 		*mh=migration rate coefficient  			                    *
* 		*plr=frac. of long-range host migrations 		                *
* 		*<w>=asymptotic average investment			                    *
*************************************************************************/
void mhXplrXw(Event *event,Event *mevent);
/********************************************************
*       Display Transient results  on screen during     *
*       during system evolution                         *
*********************************************************/
void displayOnScreen(void);
/***************************************************
*  call routines that measure and store measures   *
*  during the time loop                            *
****************************************************/
void timeMeasures(void);
#endif
