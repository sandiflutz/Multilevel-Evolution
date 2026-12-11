/* meaures.c */
#include<time.h>
#include<math.h>
#include"globals.h"
#include"tools.h"
#include"measures.h"
#include"init.h"
#include"evo.h"
#include"errordealer.h"

/********************************************************************************************************
 * Organized in 3 blocks: 	1)routines related to for general memory allocating and files. 		        *
 * 				2)routines to calculate dynamical properties of the system		                        *
 * 				3)routines to store data on files				    	                                *
 * 				4)general measuring routines that which measuring routine to call	                    *	
 ********************************************************************************************************/


/********************************************************************************************************
* 					Routines for: 							                                            *				
* 					-allocating memory 						                                            *
* 					-liberating memory                                                                  *
* 					-opening files							                                            *
* 					-closing files							                                            *
*********************************************************************************************************/
/***********************************************************
*     allocate memory for global arrays and structs        *
*     related to time measuraments                         *
************************************************************/
void allocateMemTM(void){
	int i;

	/**generic file struct to use for storing data during the system evolution**/
	gfile = malloc(sizeof(GenFile));
        
    if (!gfile) { perror("malloc"); exit(1);}
    gfile->fnsize=300;
    gfile->fname=(char *)calloc(gfile->fnsize,sizeof(char));
	gfile->fdatapath=(char *)malloc(sizeof(char)*50);
    sprintf(gfile->fdatapath,"data_manipulation/");

	/**file name components**/

    char *ngeral=(char *)calloc(200,sizeof(char));
    char *ntneg = (char *)calloc(50,sizeof(char));
	int npar=2,mul,nf;
    char nparam[npar][10];
    double expo,param[npar];
    param[0]=spar->mu;
    param[1]=spar->htrans;
	for(i=0; i<npar; ++i){
        if(param[i]==0.){
            sprintf(nparam[i],"0");
        }else{
            expo=floor(log10(param[i]));
            mul=ceil(param[i]/pow(10.,expo));
            nf=0;
            while(ceil(param[i]/pow(10.,expo))!=(int)(param[i]/pow(10.,expo))){
                --expo;
                mul=ceil(param[i]/pow(10.,expo));
                ++nf;
            }
            sprintf(nparam[i],"%de%d",mul,(int)expo);
        }
    }
	#if (NETWORK==0)
		#if (CI!=1)
        	sprintf(ngeral,"CG_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f_CI%d",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost,CI);
		#else
        	sprintf(ngeral,"CG_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost);
		#endif
	#elif (NETWORK==1)
		#if (CI!=1)
        	sprintf(ngeral,"SL_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f_rmh%d_plr%0.2f_mh%0.1f_MT%d_CI%d",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE,CI);
		#else
        	sprintf(ngeral,"SL_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f_rmh%d_plr%0.2f_mh%0.1f_MT%d",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
		#endif
	#else //smallworld
		#if (CI!=1)
        	sprintf(ngeral,"SW_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f_rmh%d_psw%0.1f_mh%0.1f_MT%d_CI%d",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost,spar->rmigh,Psw,plr,spar->mh,MIGRATION_TYPE,CI);
		#else
        	sprintf(ngeral,"SW_L%d_Ty%d_Kh%d_mu%s_ht%s_cost%0.2f_rmh%d_psw%0.1f_mh%0.1f_MT%d",L,TYPES,spar->kh,nparam[0],nparam[1],spar->cost,spar->rmigh,Psw,plr,spar->mh,MIGRATION_TYPE);
		#endif
	#endif
                
	#if (Tneg>0)
	sprintf(ntneg,"_Tpos%d_Tneg%d_CRnnA%d_CRnnB%0.1f_CRnpA%d_CRnpB%0.1f",Tpos,Tneg,(int)CRnn0,CRnn1,(int)CRnp0,CRnp1);
	#else
	sprintf(ntneg,"");
	#endif
    sprintf(gfile->fname,"%s%s",ngeral,ntneg);
    free(ngeral);
    free(ntneg);

	return;
}
/************************************************
*       Free Allocated Memory for time		    *
*       measurements				            *
*************************************************/
void freeMemTM(void){
	
	if(gfile->file){
		fclose(gfile->file);
		gfile->file = NULL;
	}
	if(gfile->fname){
		free(gfile->fname);
		gfile->fname = NULL;
	}
	if(gfile->fdatapath){
		free(gfile->fdatapath);
		gfile->fdatapath=NULL;
	}
	if(gfile){
		free(gfile);
		gfile=NULL;
	}
	#ifdef DIFBACOMPxT
	if(offcomp->vecf){
		free(offcomp->vecf);
		offcomp->vecf=NULL;
	}
        if(offcomp){
		free(offcomp);
		offcomp=NULL;
	}
	#endif

	return;
}
/********************************************
*	Open Global Files: Time Measures        *
********************************************/
void openFiles_TM(void){

#ifdef TMEAS
    int ok=0;
    unsigned long id;
    
    id = (unsigned long)time(NULL);
    
    dnl=200;
    int namelen=strlen(gfile->fname)+strlen(gfile->fdatapath)+dnl;
    int prefixlen=strlen(gfile->fname)+strlen(gfile->fdatapath)+100;
    
    char *name=(char *)calloc(namelen,sizeof(char));
    char *prefix=(char *)calloc(prefixlen,sizeof(char));
#ifdef AVERINVxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_averInvXt_%s",gfile->fdatapath,gfile->fname);
    #else
    sprintf(prefix,"%saverInvXt_%s",gfile->fdatapath,gfile->fname);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
#ifdef NUMHEVENTSxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_numheventsXt_%s",gfile->fdatapath,gfile->fname);
    #else
    sprintf(prefix,"%snumheventsXt_%s",gfile->fdatapath,gfile->fname);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
        
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
#ifdef CORRxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_corrXt_%s",gfile->fdatapath,gfile->fname);
    #else
    sprintf(prefix,"%scorrXt_%s",gfile->fdatapath,gfile->fname);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
#ifdef CLUSTERSxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_clustersXt_%s",gfile->fdatapath,gfile->fname);
    #else
    sprintf(prefix,"%sclustersXt_%s",gfile->fdatapath,gfile->fname);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
#ifdef CLUSTERS_DISTxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_clDistXt_%s",gfile->fdatapath,gfile->fname);
    #else
    sprintf(prefix,"%sclDistXt_%s",gfile->fdatapath,gfile->fname);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
#ifdef LCDIVERSxT
    #if(TEST_FILES==1)
    sprintf(prefix,"%stst_diversHMXt_%s_q%d",gfile->fdatapath,gfile->fname,Qlc);
    #else
    sprintf(prefix,"%sdiversHMXt_%s_q%d",gfile->fdatapath,gfile->fname,Qlc);
    #endif
    while(ok==0){
        sprintf(name,"%s_%ld.dat",prefix,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
    sprintf(name,"%s_%ld.dat",prefix,id);
    gfile->file=fopen(name,"w");
    if (gfile->file==NULL) { perror("malloc"); exit(1);}
#endif
    free(prefix);
    free(name);
#endif
    return;
}
/************************************************
*	Open Global Files:			                *
*	Equilibrium State Measures                  *
*************************************************/
void openFiles_ESM(void){
#ifdef STEADY_STATE_MEAS
    int ok=0;
	unsigned long id;
	char *name=NULL;
	char *prefix=NULL;
	
    setSysParVals();

    id = (unsigned long)time(NULL);
	/******seting file*************************************/ 
    //generic file struct
	gfile=malloc(sizeof(GenFile));
	if (!gfile) { perror("malloc"); exit(1);}
        
    gfile->fnsize=300;
    gfile->fname=(char *)malloc(sizeof(char)*gfile->fnsize);
    gfile->fdatapath=(char *)malloc(sizeof(char)*50);
    sprintf(gfile->fdatapath,"data_manipulation/");
        
    int dnl=200;
    int namelen=strlen(gfile->fname)+strlen(gfile->fdatapath)+dnl;
    int prefixlen=strlen(gfile->fdatapath)+10;
    name=(char *)calloc(namelen,sizeof(char));
    prefix=(char *)calloc(prefixlen,sizeof(char));

    #if(TEST_FILES==1)
    sprintf(prefix,"%stst",gfile->fdatapath);
    #else
    sprintf(prefix,"%s",gfile->fdatapath);
    #endif
#ifdef AVINVxRH
	//related routine: averInvXrh

	#if(NETWORK==0)
    sprintf(gfile->fname,"%savInvXrh_CG_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost);
	#else
    sprintf(gfile->fname,"%savInvXrh_SL_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f_rmh%d_plr%0.2f_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
	#endif
	
#endif
#if AVINVxGH
	//related routine: averInvXgh
    #if(NETWORK==0)
    sprintf(gfile->fname,"%savInvXgh_CG_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f%s",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost);
    #else
    sprintf(gfile->fname,"%savInvXgh_SL_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f_rmh%d_plr%0.2f_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
    #endif
#endif
#ifdef AVINVxHT
	//related routine: averInvXht

	#if(NETWORK==0)
    sprintf(gfile->fname,"%savInvXht_CG_L%d_Ty%d_Kh%d_mu%.1e_cost%0.2f",prefix,L,TYPES,spar->kh,spar->mu,spar->cost);
	#else
    sprintf(gfile->fname,"%savInvXht_SL_L%d_Ty%d_Kh%d_mu%.1e_cost%0.2f_rmh%d_plr%0.2f_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->cost,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
	#endif
#endif
#ifdef AVINVxCOST
	//related routine: averInvXcost
	#if (NETWORK==0)
	sprintf(gfile->fname,"%savInvXcost_CG_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans);
	#else
	sprintf(gfile->fname,"%savInvXcost_SL_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_rmh%d_plr%0.2f_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
	#endif
#endif
#ifdef AVINVxPlr
	//related routine: averInvXplr

	#if (NETWORK==0)
    printSimulationNetworkErrorMessage();
    exit(1);
	#else
	sprintf(gfile->fname,"%savInvXplr_SL_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f_rmh%d_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost,spar->rmigh,spar->mh,MIGRATION_TYPE);
	#endif
#endif
#if AVINVxMH
	//related routine: averInvXmh

	#if (NETWORK==0)
    printSimulationNetworkErrorMessage();
	exit(1);
	#else
    sprintf(gfile->fname,"%savInvXmh_SL_L%d_Ty%d_Kh%d_mu%.1e_ht%.1e_cost%0.2f_rmh%d_plr%0.2f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->htrans,spar->cost,spar->rmigh,spar->plr,MIGRATION_TYPE);
	#endif
	
#endif
#ifdef COSTxHTxAVINV
	//related routine: costXhtXw
    #if (NETWORK==0)
    sprintf(gfile->fname,"%scostXhtXaverW_CG_L%d_Ty%d_Kh%d_mu%.1e",prefix,L,TYPES,spar->kh,spar->mu);
    #else
    sprintf(gfile->fname,"%scostXhtXaverW_SL_L%d_Ty%d_Kh%d_mu%.1e_rmh%d_plr%0.2f_mh%0.1f_MT%d",prefix,L,TYPES,spar->kh,spar->mu,spar->rmigh,spar->plr,spar->mh,MIGRATION_TYPE);
    #endif
#endif
#ifdef RHxMHxAVINV
	//related routine: rhXmhXw
    
    #if (NETWORK==0)
    printSimulationNetworkErrorMessage();
	exit(1);
    #else
    sprintf(gfile->fname,"%srhXmhXw_SL_L%d_Ty%d_mu%.1e_ht%.1e_cost%0.2f_rmh%d_plr%0.2f_MT%d",prefix,L,TYPES,spar->mu,spar->htrans,spar->cost,spar->rmigh,spar->plr,MIGRATION_TYPE);
    #endif
#endif
#ifdef MHxPLRxAVINV
	//related routine: mhXplrXw
	
    #if (NETWORK==0)//well-mixed
    printSimulationNetworkErrorMessage();
	exit(1);
    #elif (NETWORK==1)//square-lattice
    sprintf(gfile->fname,"%smhXplrXaverW_SL_L%d_Ty%d_cost%0.2f_mu%.1e_ht%.1e_rmh%d_MT%d",prefix,L,TYPES,spar->mu,spar->htrans,spar->cost,spar->rmigh,MIGRATION_TYPE);
    #else//small-world
    sprintf(gfile->fname,"%smhXplrXaverW_SW_L%d_Ty%d_cost%0.2f_mu%.1e_ht%.1e_rmh%d_MT%d",prefix,L,TYPES,spar->mu,spar->htrans,spar->cost,spar->rmigh,MIGRATION_TYPE);
    #endif
#endif
	
	while(ok==0){
        sprintf(name,"%s_%ld.dat",gfile->fname,id);
        gfile->file=fopen(name,"r");
        if(gfile->file!=NULL){
            ++id;
            fclose(gfile->file);
        }else{
            ok=1;
        }
    }
               
	sprintf(name,"%s_%ld.dat",gfile->fname,id);
    gfile->file=fopen(name,"w");

    free(prefix);
    free(name);
#endif
	return;
}
/************************************************
*   		Close Global Files                  *                    
*************************************************/
void closeFiles(void){
	
	if(gfile->file!=NULL){
		fclose(gfile->file);
		gfile->file=NULL;
	}

	return;
}
/////////////////////////////////////////////////////////////////////////////////////////////////
/********************Specific Measuring Tools****************************************************/
/********************************************************************************
*	Sets a Mh scale for equilibrium measurements that varie Mh (host 	        *
*	migration coefficient) 							                            *
*	-mhvec[] is the vector with the values of Mh used for the measurement	    *
*	-idnax is the size of mhvec						                            *
*	-mhmax is the maximum value of Mh used in the mesurements		            *
*********************************************************************************/
void setMhScale(int idmax,double mhmax,double *mhvec){
	int idmh;
	mhvec[0]=MhMin;
	idmh=1;
	do{
		if(mhvec[idmh-1]<2.){
			mhvec[idmh]=mhvec[idmh-1]+0.5;
		} else if(mhvec[idmh-1]<6.){
			mhvec[idmh]=mhvec[idmh-1]+1.;
		} else if(mhvec[idmh-1]<10.){
			mhvec[idmh]=mhvec[idmh-1]+2.;
		}else if(mhvec[idmh-1]<14.){
			mhvec[idmh]=mhvec[idmh-1]+4.;
		}else if(mhvec[idmh-1]<20.){
			mhvec[idmh]=mhvec[idmh-1]+6.;
		}else if(mhvec[idmh-1]<50.){
			mhvec[idmh]=mhvec[idmh-1]+10.;
		}else if(mhvec[idmh-1]<80.){
			mhvec[idmh]=mhvec[idmh-1]+15.;
		}else if(mhvec[idmh-1]<120.){
			mhvec[idmh]=mhvec[idmh-1]+20.;
		}else if(mhvec[idmh-1]<150.){
			mhvec[idmh]=mhvec[idmh-1]+30.;
		}else if(mhvec[idmh-1]<400.){
			mhvec[idmh]=mhvec[idmh-1]+50.;
		}else if(mhvec[idmh-1]<600.){
			mhvec[idmh]=mhvec[idmh-1]+100.;
		}else if(mhvec[idmh-1]<1000.){
			mhvec[idmh]+=mhvec[idmh-1]+200.;
		}else if(mhvec[idmh-1]<1500.){
			mhvec[idmh]=mhvec[idmh-1]+250.;
		}else if(mhvec[idmh-1]<2000.){
			mhvec[idmh]=mhvec[idmh-1]+500.;
		}else if(mhvec[idmh-1]>=2000.){
			mhvec[idmh]=mhvec[idmh-1]+1000.;
		}
		++idmh;
	}while((mhvec[idmh]<mhmax)&&(idmh<idmax));
	return;
}
/************************************************************************************************
*       Set the transition times for steady steady measures calculated over the cost paramenter *
*************************************************************************************************/
void createVecCostEqTimes(double ci,double cmax,double dc,double *cost_ttrans,double *cost_twind){
    int i,n;
    double c;

    n=(int)((cmax-ci)/dc);
    c=ci;
    for(i=0; i<n; ++i){
        #if (NETWORK==0)//well-mixed
		if(c<=0.07){
            cost_ttrans[i]=50000.;
            cost_twind[i]=20000.;
		}else if(c<=0.10){
            cost_ttrans[i]=100000.;
            cost_twind[i]=20000.;
		}else{
			cost_ttrans[i]=150000.;
            cost_twind[i]=20000.;
		}
        #else
        if(c<=0.07){
            cost_ttrans[i]=45000.;
            cost_twind[i]=10000.;
        }else if(c<=0.10){
            cost_ttrans[i]=45000.;
            cost_twind[i]=55000.;
		}else{
            cost_ttrans[i]=60000.;
            cost_twind[i]=50000.;
		}
        #endif
        c+=dc;
    }
    
    return;
}
/////////////////////////////////////////////////////////////////////////////////////////////////
/************************************************************************************************
* 		Routines for calculating dynamical properties of the system			                    *
*************************************************************************************************/
/****************************************************************
 * 	calculate investment distribution among hosts		        *
 ****************************************************************/
void calcInvDist(double binsize,double *hist_inv){
	int i,nh,id,idh;
	double w;

	nh=listh->usize;

	for(i=0; i<nh; ++i){
		idh=listh->vec[i];
        w=sw[idh]/spar->micr[idh];
		id=(int)(w/binsize);
		hist_inv[id]+=1.;
	}


	return;
}
/****************************************************************************************
*    calculate and store average investment and its distribution among clusters.	    *
*    (make sure *averwdistcl is initialized before calling this routine for the 	    *
*    first time)									                                    *
*****************************************************************************************/
void calcAverInvDist(int nbins,double *averwdistcl){
	int i,id,idmax,nh,nclusters;
	double binsize;
	double clwstats[2];
	int *hist=NULL;
	int *labels=NULL;
	double *wcl=NULL;

	binsize=(double)1./nbins;

	nh=listh->usize;
    
	labels=(int *)calloc(nh,sizeof(int));
                
	maxclw=malloc(sizeof(ClusterFullID));
	if (!maxclw){ perror("malloc"); exit(1);}
              
	/*set different labels on different clusters with Hoshen-Kopelman-like algorithm using list of hosts instead of the full lattice*/
	setClusterLabelsWithList(listh,inverselisth,neighbor,LEFT,UP,labels);
	/*fix cluster labels so they include all the integers between 0 and @numclusters-1*/
	nclusters=fixClusterLbOrder(nh,labels);
	wcl=(double *)calloc(nclusters,sizeof(double));
                
	/*calculating average investment in each cluster and also finding the investment and label of the best cluster*/
	findHighestInvCluster(nclusters,labels,wcl,clwstats,maxclw);
                
	/*Histogram: calculating the fraction of clusters for each investment bin*/
	idmax=nbins-1;
	hist=(int *)calloc(nbins,sizeof(int));
	memset(hist,0,sizeof(int)*nbins);
                
	for(i=0; i<nclusters;++i){
		id=(int)(wcl[i]/binsize);
		if(id>idmax)id=idmax;
		++hist[id];
	}
	for(i=0; i<nbins;++i){
		averwdistcl[i]+=((double)hist[i]/nclusters);
	}

		
	free(hist);
	free(labels);
	free(wcl);
	if(maxclw){
		free(maxclw);
		maxclw=NULL;
	}

	return;
}
/****************************************************************
*	Calculate the average investment in each cluster, 	        *
*	the label of the cluster with the highest 		            *
*	investment and its size. Return the system average	        *
*	investment.						                            *
*****************************************************************/
void findHighestInvCluster(int ncl,int *labels,double *wcl,double *clwstats,ClusterFullID *clid){
	int i,j,idh,nh;
	double averwcl,averwcl2,*ntotcl,swtmp;

	ntotcl=(double *)malloc(sizeof(double)*ncl);

	nh=listh->usize;

	/*initializing the average investment of each cluster i, wcl[i], and the related total microbial abundance,ntotcl[i]*/
	for(i=0; i<ncl; ++i){
		wcl[i]=0.;
		ntotcl[i]=0.;
	}

	/*calculating wcl[i] and the average investment in the system*/
	for(i=0; i<nh; ++i){		
		idh=listh->vec[i];
        wcl[labels[i]]+=sw[idh];
        ntotcl[labels[i]]+=spar->micr[idh];
        swtmp=0.;
        for(j=0; j<TYPES; ++j){
            swtmp+=spar->inv[j]*bac[idh*TYPES+j];
        }
	}
	
    clid->stateCL=0.;
	clid->whichLBF=0;
	averwcl=0.;
	averwcl2=0.;
	for(i=0; i<ncl; ++i){
        wcl[i]/=ntotcl[i];
		if(wcl[i]>clid->stateCL){
			clid->stateCL=wcl[i];
			clid->whichLBF=i;
		}
		averwcl+=wcl[i];
		averwcl2+=wcl[i]*wcl[i];
	}

	if(ncl>1){
		averwcl=averwcl/((double)ncl);
		averwcl2=averwcl2/((double)ncl);
		clwstats[0]=averwcl;
		clwstats[1]=averwcl2-averwcl*averwcl;
		if(clwstats[1]<=EPS*EPS){
			clwstats[1]=0.;
		}else{
			clwstats[1]=sqrt(clwstats[1]);
		}
	}else{
		clwstats[0]=wcl[0];
		clwstats[1]=0.;
	}

	free(ntotcl);
	return;
}
/********************************************************
*  Find the number of clusters with similar investment	*
*********************************************************/
int findSimilarInvClusters(int numcl,double targetw, double eps, double *wcl){
	int i,nscl;

	nscl=0;
	for(i=0; i<numcl; ++i){
		if((wcl[i]>=targetw-eps)&&(wcl[i]<=targetw+eps)){
			++nscl;
		}
	}

	return nscl;
}
/////////////////////////////////////////////////////////////////////////////////////////
/****************************************************************************************
* 				Routines for storing data on files			                            *
*****************************************************************************************/
/********************************************************
*   stores the average investment in the system         *
*	->Def: avInv=sum_ij(bac_ij*inv_j)/sum_ij(bacij)     *
*	where i is the host index, j is the type of         *
*   	bacteria index, bac_ij is the abundance of      *
*   	type j in host i and inv_j is the investment    *
*   	of type j.                                      *
*   	->When TYPES=2:                                 *
*   		->inv is either 0 (for neutrals)            *
*   		or 1 (for helpers)                          *
*   		->avInv is the mean frequency of            *
*   		helpers in the system                       *
*********************************************************/
void averInvestmentXt(void){
	int nh;
	
	nh=listh->usize;
	
	#if (NETWORK>0)//square lattice
	int nclusters;
	double clsizestats[2],clwstats[2];
	int *labels=NULL;
	int *clsize=NULL;
	double *wcl=NULL;
	ClusterMinimumID maxclsize; 
	if(stime->Tnow==0.){
		fprintf(gfile->file,"#1:t 2:wsys 3:wb 4:clsizeb 5:wcl 6:stdwcl 7:maxclsize 8:wl 9:<clsize> 10:stdclsize 11:nh 12:ntot 13:<rho_e> 14:cost 15:ht 16:mh \n");
        #if (DISPLAY!=0)
		printf("#1:t 2:wsys 3:wb 4:clsizeb 5:wcl 6:stdwcl 7:maxclsize 8:wl 9:<clsize> 10:stdclsize 11:nh 12:ntot 13:<rho_e> 14:cost 15:ht 16:mh\n");
        #endif
	}
	maxclw=malloc(sizeof(ClusterFullID));
	if (!maxclw){ perror("malloc"); exit(1);}

	labels=(int *)calloc(nh,sizeof(int));

	/*set different labels on different clusters with Hoshen-Kopelman-like algorithm using list of hosts instead of the full lattice*/
	setClusterLabelsWithList(listh,inverselisth,neighbor,LEFT,UP,labels);	

	/*fix cluster labels so they include all the integers between 0 and @numclusters-1*/
	nclusters=fixClusterLbOrder(nh,labels);
	clsize=(int *)calloc(nclusters,sizeof(int));
	/*calculating the size of each clusters and also finding the size and label of the largest cluster*/
	(void)calcClusterSizeStats(nh,nclusters,labels,clsize,clsizestats,&maxclsize);

	wcl=(double *)calloc(nclusters,sizeof(double));
	/*calculating average investment in each cluster and also finding the investment and label of the best cluster*/
	findHighestInvCluster(nclusters,labels,wcl,clwstats,maxclw);//returns system average investment
	maxclw->sizeCLF=clsize[maxclw->whichLBF];//size of the best cluster
	/*storing data*/
    fprintf(gfile->file,"%f %f %f %d %f %f %d %f %f %f %d %f %f %f %f %f\n",stime->Tnow,mdaver->wsys,wcl[maxclw->whichLBF],clsize[maxclw->whichLBF],clwstats[0],clwstats[1],clsize[maxclsize.whichLB],wcl[maxclsize.whichLB],clsizestats[0],clsizestats[1],nh,mdaver->allmicr,mdaver->averhoe,spar->cost,spar->htrans,spar->mh);
    #if (DISPLAY!=0)
    printf("t=%f wsys=%f wb=%f clsizeb=%d <wcl>=%f stdwcl=%f maxclsize=%d wl=%f <clsize>=%f stdclsize=%f nh=%d ntot=%f <rho_e>=%f cost=%f ht=%f mh=%f dth=%f\n",stime->Tnow,mdaver->wsys,wcl[maxclw->whichLBF],clsize[maxclw->whichLBF],clwstats[0],clwstats[1],clsize[maxclsize.whichLB],wcl[maxclsize.whichLB],clsizestats[0],clsizestats[1],nh,mdaver->allmicr,mdaver->averhoe,spar->cost,spar->htrans,spar->mh,stime->dth);
    #endif
	if(labels){
		free(labels);
		labels=NULL;
	}
	if(clsize){
		free(clsize);
		clsize=NULL;
	}
	if(wcl){
		free(wcl);
		wcl=NULL;
	}
	if(maxclw){
		free(maxclw);
		maxclw=NULL;
	}
	#else
	if(stime->Tnow==0.){
		fprintf(gfile->file,"#1:t 2:<w> 3:nh/N 4:cost 5:ht 6:rh\n");
        #if (DISPLAY!=0)
		printf("#1:t 2:<w> 3:nh/N 4:cost 5:ht 6:rh\n");
        #endif
	}

	fprintf(gfile->file,"%f %f %f %f %d %f %f\n",stime->Tnow,mdaver->wsys,mdaver->averwi,mdaver->allmicr,nh,spar->cost,spar->htrans);
    #if (DISPLAY!=0)
	printf("t=%f wsys=%f <wi>=%f ntot=%f nh=%d cost=%f ht=%f\n",stime->Tnow,mdaver->wsys,mdaver->averwi,mdaver->allmicr,nh,spar->cost,spar->htrans);
    #endif

	#endif
        return;
}
/**************************************
*  snapshot of host network           *
*  The colors indicate the acumulated *
*  investment of each host            *
***************************************/
void save_config(void){
    int i,j,id,cnamelen,snamelen,dnl;
    double pointsize,w;
    char *name=NULL;
    char *prefix=NULL;
	char *namedat=NULL;
	char *name_gp=NULL;
	char *nt_format=NULL;
    FILE *fconfig = NULL;
	FILE *fgp = NULL;
	
	/****creating files (if there are file with the same names, there are subscribed)********/
	
	//file name sizes
	dnl=20;
    cnamelen=gfile->fnsize+dnl;//core name length
        
	//core name structure
    name=(char *)calloc(cnamelen,sizeof(char));//base name
    sprintf(name,"snapshot_%s",gfile->fname);
	
	nt_format=(char *)calloc(dnl,sizeof(char));//format of the time term, on the name (files for animations have to be ordered: better to use a 0<t<1 format)
#if (FIG_EXT==0)
    sprintf(nt_format,"idt%f",stime->Tnow/stime->Tf);
#else
    sprintf(nt_format,"Tf%f",stime->Tnow);
#endif
	
	//file names for data and for gnuplot script
	snamelen=cnamelen+strlen(gfile->fdatapath)+strlen(nt_format)+dnl;//length of the specific file names
    int prefixlen=strlen(gfile->fdatapath)+10;
	namedat=(char *)calloc(snamelen,sizeof(char));//data file name
    name_gp=(char *)calloc(snamelen,sizeof(char));//name for the gnuplot data file
    prefix=(char *)calloc(prefixlen,sizeof(char));

    #if (TEST_FILES==1)
    sprintf(prefix,"%stst",gfile->fdatapath);
    #else
    sprintf(prefix,"%s",gfile->fdatapath);
    #endif
    sprintf(namedat,"%s%s_%s.dat",prefix,name,nt_format);
    sprintf(name_gp,"%s%s_%s.gp",prefix,name,nt_format);
    
    fconfig = fopen(namedat,"w");
    fgp = fopen(name_gp,"w");

	/*********Defining point size for NIntervthe gnuplot script****************************************/

    if(L>=100){
        pointsize=0.85;
    }else if(L>=50){
        pointsize=1.5;
    }else{
        pointsize=2;
    }
	/*******setting average investment per host vector and filling data file***********************/

    
    for(i = 0; i < L; ++i){//linha
        for(j = 0; j < L; ++j){//coluna
            id=j+i*L;
            w=sw[id]/spar->micr[id];
            switch(host[id]){
                case 0: fprintf(fconfig,"%d %d %f %f %f %d\n",i,j,-1.,mdaver->wsys,mdaver->averwi,mdaver->nhosts);
                        break;
                case 1:	fprintf(fconfig,"%d %d %f %f %f %d\n",i,j,w,mdaver->wsys,mdaver->averwi,mdaver->nhosts);
                        break;
            }
        }
        fprintf(fconfig,"\n");
    }

	/*********filling gnuplot file**********************************************/
#if (FIG_EXT==0)
    fprintf(fgp,"set term png size 540,540\n");
	fprintf(fgp,"set output'%s_idt%f.png'\n",name,stime->Tnow/stime->Tf);
#else
    fprintf(fgp,"set term post eps enha color 20\n");
    fprintf(fgp,"set output'%s_Tf%f_fm.eps'\n",name,stime->Tnow);
#endif
    fprintf(fgp,"unset tics\n");
    fprintf(fgp,"unset border\n");
    fprintf(fgp,"set lmargin 0\n");
    fprintf(fgp,"set rmargin 0\n");
    fprintf(fgp,"set tmargin 0\n");
    fprintf(fgp,"set bmargin 0\n");
    fprintf(fgp,"set size square\n");
    fprintf(fgp,"unset key\n");
    fprintf(fgp,"L=%d\n",L);
    fprintf(fgp,"set yr[0:L-1]\n");
    fprintf(fgp,"set xr[0:L-1]\n");
    //fprintf(fgp,"set title'{/=15 %0.0f}'\n",stime->Tnow);
    fprintf(fgp,"set pointsize %0.2f\n",pointsize);
    fprintf(fgp,"rgb(r,g,b) = 65536 * int(r) + 256 * int(g) + int(b)\n");
    fprintf(fgp,"plot '%s_%s.dat' u 1:(($3<0)?$2:1/0):(rgb(0,0,0)) w p pt 5 lc rgb variable,\\\n",name,nt_format);
    fprintf(fgp,"'%s_%s.dat' u 1:(($3>=0)?$2:1/0):(rgb(255*(1-$3),0,255*$3)) w p pt 5 lc rgb variable\n",name,nt_format);

    /***freeing allocated memory and closing files******/
	free(nt_format);
    free(prefix);
    free(name);
    free(name_gp);
    free(namedat);
	fclose(fconfig);
    fclose(fgp);
    
    return;
}
/*************************************************************************
*   store EvMeasures *meas;investment distribution among hosts and       *
*   create a gnuplot script to create graphics                           *
**************************************************************************/
void invDistXt(void){
    int i,nh,nbins=100,namelen,dnl;
	double binsize;
    double *hist_inv=NULL;
    char *name=NULL;
    char *prefix=NULL;
    char *namedat=NULL;
    char *name_gp=NULL;
    char *nt_format=NULL;
    FILE *fhist=NULL;
    FILE *fgp=NULL;

	/****creating files (existing files with the same name are overwritten)********/
	dnl=100;
	namelen=strlen(gfile->fname)+strlen(gfile->fdatapath)+dnl;
	int prefixlen=strlen(gfile->fdatapath)+10;
    nt_format=(char *)malloc(sizeof(char)*dnl);//base name
    name=(char *)malloc(sizeof(char)*namelen);//format of the time term, on the name (files for animations have to be ordered: better to use a 0<t<1 format)
    namedat=(char *)malloc(sizeof(char)*(namelen+dnl));//data file name
    name_gp=(char *)malloc(sizeof(char)*(namelen+dnl));//name for the gnuplot data file
                                                       
    prefix=(char *)malloc(sizeof(char)*prefixlen);
#if (TEST_FILES==1)
    sprintf(prefix,"%stst",gfile->fdatapath);
#else
    sprintf(prefix,"%s",gfile->fdatapath);
#endif
        
	sprintf(name,"invDistXt_%s",gfile->fname);

#if (FIG_EXT==0)
    sprintf(nt_format,"idt%f",(double)stime->Tnow/stime->Tf);
#else
    sprintf(nt_format,"Tf%f",stime->Tnow);
#endif
    sprintf(namedat,"%s%s_%s.dat",prefix,name,nt_format);
    sprintf(name_gp,"%s%s_%s.gp",prefix,name,nt_format);
	fhist = fopen(namedat,"w");
    fgp = fopen(name_gp,"w");
	/*******setting histogram and investment frequency per host vectors***********************/
	
	hist_inv=(double *)calloc(nbins,sizeof(double));
	memset(hist_inv,0.,sizeof(double)*nbins);
	binsize=1./(double)nbins;

    calcInvDist(binsize,hist_inv);

	/*******************filling data file*****************************/

    nh=listh->usize;
	
	if(stime->Tnow==0.)fprintf(fhist,"#1:average inv. in hosts 2:frac. of hosts 3:numsteps\n");
	for(i=0; i<nbins; ++i){
		fprintf(fhist,"%f %f %f %f %f %f %d\n",(double)i*binsize,(double)hist_inv[i]/nh,stime->Tnow,mdaver->wsys,mdaver->averhoe,mdaver->allmicr,nh);
        #if (DISPLAY!=0)
		printf("w_bin=%f f(w)=%f t=%f wsys=%f <rho_e>=%f ntot=%f nh=%d\n",(double)i*binsize,(double)hist_inv[i]/nh,stime->Tnow,mdaver->wsys,mdaver->averhoe,mdaver->allmicr,nh);
        #endif
	}
	
	/*******************filling gnuplot file*****************************/

#if (FIG_EXT==0)
       fprintf(fgp,"set term png size 720,540\n");
       fprintf(fgp,"set output'%s_idt%f.png'\n",name,(double)stime->Tnow/stime->Tf);
#else
        fprintf(fgp,"set term post eps enha color 20\n");
        fprintf(fgp,"set output'%s_Tf%f_fm.eps'\n",name,stime->Tnow);
#endif

	fprintf(fgp,"set title'{/=15 time steps=%f}'\n",stime->Tnow);
	fprintf(fgp,"set xr[0:1]\n");
	fprintf(fgp,"set yr[0:1]\n");
	fprintf(fgp,"set xlabel'{/=25 av. inv. in host}'\n");
	fprintf(fgp,"set ylabel'{/=25 frac. of hosts}'\n");
	fprintf(fgp,"plot '%s_%s.dat' u 1:2 w l lw 3 lc 1\n",name,nt_format);

	/**freeing allocated memory and closing files**/

	free(hist_inv);
	free(name);
	free(prefix);
	free(namedat);
	free(name_gp);
	free(nt_format);
	fclose(fhist);
	fclose(fgp);
	return;
}
/************************************************************************
* 	Stores the following cluster related measures: 	            		*
* 	->Highest cluster average investment (=best clluster)		        *
* 	->Cluster size of the best cluster				                    *
* 	->Investment of the largest cluster				                    *
* 	->Size of the largest cluster					                    *
* 	->number of clusters						                        *
* 	->average cluster size and related standart deviation               *
* 	->System average investment					                        *
* 	->Number of hosts						                            *		
*************************************************************************/
void clustersXt(void){
	int i,nh,nclusters;
	double clstats[2],clwstats[2],meanwcl,meanwcl2,stdwcl;
	int *labels=NULL;
	int *clsize=NULL;
	double *wcl=NULL;
	ClusterMinimumID maxclsize; 
	
	nh=listh->usize;

	if(stime->Tnow==0.){
		fprintf(gfile->file,"#1:time 2:<w> of the best cluster 3:cluster size of the best cluster 4:<w> of the largest cluster 5:size of the largest cluster 6:#ofclusters 7:mean cluster size 8:std(clsize) 9:<w> 10:<wcl> 11:std(wcl) 12:nh\n");
	}
	maxclw=malloc(sizeof(ClusterFullID));
	if (!maxclw){ perror("malloc"); exit(1);}

	labels=(int *)calloc(nh,sizeof(int));

	/*set different labels on different clusters with Hoshen-Kopelman-like algorithm using list of hosts instead of the full lattice*/
	setClusterLabelsWithList(listh,inverselisth,neighbor,LEFT,UP,labels);	

	/*fix cluster labels so they include all the integers between 0 and @numclusters-1*/
	nclusters=fixClusterLbOrder(nh,labels);
	clsize=(int *)calloc(nclusters,sizeof(int));
	/*calculating the size of each clusters and also finding the size and label of the largest cluster*/
	(void)calcClusterSizeStats(nh,nclusters,labels,clsize,clstats,&maxclsize);

	wcl=(double *)calloc(nclusters,sizeof(double));
	/*calculating average investment in each cluster and also finding the investment and label of the best cluster*/
	findHighestInvCluster(nclusters,labels,wcl,clwstats,maxclw);//returns system average investment
	maxclw->sizeCLF=clsize[maxclw->whichLBF];//size of the best cluster

	/*calculating mean cluster average investment and the related standart deviation*/	
	meanwcl=0.;
	meanwcl2=0.;
	for(i=0; i<nclusters; ++i){
		meanwcl+=wcl[i];
		meanwcl2+=wcl[i]*wcl[i];
	}
	meanwcl/=(double)nclusters;
	meanwcl2/=(double)nclusters;
	if(meanwcl2>0.){
		stdwcl=meanwcl2-meanwcl*meanwcl;
		stdwcl=sqrt(stdwcl);
	}else{
		stdwcl=0.;
	}
	
    /*storing data on file*/
    fprintf(gfile->file,"%f %f %d %f %d %d %f %f %f %f %f %d %f %f\n",stime->Tnow,maxclw->stateCL,maxclw->sizeCLF,wcl[maxclsize.whichLB],maxclsize.sizeCL,nclusters,clstats[0],clstats[1],mdaver->wsys,meanwcl,stdwcl,nh,mdaver->allmicr,mdaver->averhoe);
    #if (DISPLAY!=0)
    printf("t=%f bestClInv=%f BestClsize=%d LargestClInv=%f LargestClsize=%d ncl=%d <clsize>=%f std(clsize)=%f wsys=%f <wcl>=%f std(wcl)=%f nh=%d ntot=%f <rho_e>=%f\n",stime->Tnow,maxclw->stateCL,maxclw->sizeCLF,wcl[maxclsize.whichLB],maxclsize.sizeCL,nclusters,clstats[0],clstats[1],mdaver->wsys,meanwcl,stdwcl,nh,mdaver->allmicr,mdaver->averhoe);
    #endif

	/****freeing allocated memory*****/
	free(labels);
	free(wcl);
	free(clsize);
	if(maxclw){
		free(maxclw);
		maxclw=NULL;
	}
	return;
}
/********************************************************
*       Stores transient investment distribution among  *
*       clusters: 					                    *
*       -> time 					                    *
*       -> all possible average investments, <w>	    *
*       ->fraction of clusters in each 			        *
*         bin (int)(<w>/binsize)			            *
*********************************************************/
void clustersInvDistXt(void){
	int nh,nclusters;
	int i,id,idmax,nbins=100;
	double clwstats[2];
	double binsize;
	int *hist=NULL;
	int *labels=NULL;
	double *wcl=NULL;
	
	binsize=1./(double)nbins;//investment bin size

	nh=listh->usize;

	if(stime->Tnow==0.){
		fprintf(gfile->file,"#1:time 2:<w> 3:frac. of clusters with average investment=<w> |Binsize=%f\n",binsize);
	}

	labels=(int *)calloc(nh,sizeof(int));
	maxclw=malloc(sizeof(ClusterFullID));
	if (!maxclw){ perror("malloc"); exit(1);}

	/*set different labels on different clusters with Hoshen-Kopelman-like algorithm using list of hosts instead of the full lattice*/
	setClusterLabelsWithList(listh,inverselisth,neighbor,LEFT,UP,labels);	

	/*fix cluster labels so they include all the integers between 0 and @numclusters-1*/
	nclusters=fixClusterLbOrder(nh,labels);

	wcl=(double *)calloc(nclusters,sizeof(double));
	/*calculating average investment in each cluster and also finding the investment and label of the best cluster*/
	findHighestInvCluster(nclusters,labels,wcl,clwstats,maxclw);
	/*Histogram: calculating the fraction of clusters for each investment bin*/
	idmax=nbins-1;
	hist=(int *)calloc(nbins,sizeof(int));
	memset(hist,0,sizeof(int)*nbins);
	for(i=0; i<nclusters;++i){
		id=(int)(wcl[i]/binsize);
		if(id>idmax)id=idmax;
		++hist[id];
	}
	/*storing data*/
	for(i=0; i<nbins; ++i){
		fprintf(gfile->file,"%f %f %f %f %d %d %f %f\n",stime->Tnow,(double)i/nbins,(double)hist[i]/nclusters,mdaver->wsys,nclusters,nh,mdaver->allmicr,mdaver->averhoe);
        #if (DISPLAY!=0)
		printf("t=%f wi=%f cl_frac=%f wsys=%f nclusters=%d nh=%d ntot=%f <rho_e>=%f\n",stime->Tnow,(double)i/nbins,(double)hist[i]/nclusters,mdaver->wsys,nclusters,nh,mdaver->allmicr,mdaver->averhoe);
        #endif
	}

	/****freeing allocated memory*****/
	free(hist);
	free(labels);
	free(wcl);
	if(maxclw){
		free(maxclw);
		maxclw=NULL;
	}
	return;
}
/***************************************************
*  stores the number of host events per            * 
*  microbial time steps                            *
****************************************************/
void numHostEventsPerDtXt(void){
	if(stime->Tnow==0.){
		if(spar->mh>0.){
			fprintf(gfile->file,"#1:t 2:nb 3:nd 4:nm 5:wsys 6:<wi> 7:<rho_e> 8:ntot 9:nh\n");
			printf("#1:t 2:nb 3:nd 4:nm 5:wsys 6:<wi> 7:<rho_e> 8:ntot 9:nh\n");
		}else{
			fprintf(gfile->file,"#1:t 2:nb 3:nd 4:wsys 5:<wi> 6:<rho_e> 7:ntot 8:nh\n");
			printf("#1:t 2:nb 3:nd 4:wsys 5:<wi> 6:<rho_e> 7:ntot 8:nh\n");
		}
	}
	
	if(spar->mh>0.){
		fprintf(gfile->file,"%f %d %d %d %f %f %f %f %d\n",stime->Tnow,meas->numb,meas->numd,meas->nummh,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,mdaver->nhosts);
		fprintf(gfile->file,"t=%f nb=%d nd=%d nm=%d wsys=%f <wi>=%f <rho_e>=%f ntot=%f nh=%d\n",stime->Tnow,meas->numb,meas->numd,meas->nummh,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,mdaver->nhosts);
	}else{
		fprintf(gfile->file,"%f %d %d %f %f %f %f %d\n",stime->Tnow,meas->numb,meas->numd,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,mdaver->nhosts);
		fprintf(gfile->file,"t=%f nb=%d nd=%d wsys=%f <wi>=%f <rho_e>=%f ntot=%f nh=%d\n",stime->Tnow,meas->numb,meas->numd,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,mdaver->nhosts);
	}

	return;
}
/****************************************************************
* 	store spatial correlation for lattice ocupation 	        *
* 	as a function of time and distance 			                *
*****************************************************************/
void spatialCorrXt(void){
	int i,j,r,rmax,nh,nnodes,ncw,id,idx,idy,idv,idvx,idvy,hdif;
	double corrh,corrw,wdif,wid,widv;
	int **dxdy=NULL;

	if(stime->Tnow==0.){
		if(gfile->file==NULL){
			printf("You are trying to write in a file that doesn't exist.\n");
			exit(1);
		}else{
			fprintf(gfile->file,"#1:time 2:r 3:corrh 4:corrw 5:wsys 6:<wi> 7:<rhoe> 8:ntot 9:nh 10:nhfree 11:wsysfree 12:<wi>free 13:<rhoe>free 14:ntotfree\n");
            #if (DISPLAY!=0)
			printf("#1:time 2:r 3:corrh 4:corrw 5:wsys 6:<wi> 7:<rhoe> 8:ntot 9:nh 10:nhfree 11:wsysfree 12:<wi>free 13:<rhoe>free 14:ntotfree\n");
            #endif
		}
	}

	nh=listh->usize;

	/*--Correlation measures--*/

	rmax=3*L/10;
	for(r=1; r<=rmax; ++r){
		corrh=0.;
		corrw=0.;
		
		nnodes=VIZ*r;
		dxdy=(int **)malloc(sizeof(int *)*nnodes);
		for(j=0; j<nnodes; ++j){
			dxdy[j]=(int *)malloc(sizeof(int)*2);
		}

		findSLCircle(r,VIZ,dxdy);
		ncw=0;
		for(i=0; i<nh; ++i){
			id=listh->vec[i];
			idy=(int)(id/L);
			idx=id-idy*L;
            wid=sw[id]/spar->micr[id];
			for(j=0; j<nnodes; ++j){
				idvx=(idx+dxdy[j][0]+L)%L;	
				idvy=(idy+dxdy[j][1]+L)%L;
				idv=idvx+idvy*L;
				if(host[id]+host[idv]==2){
                    widv=sw[idv]/spar->micr[idv];
					wdif=(wid-widv);
                    if(wdif<0.)wdif*=-1.;
                    corrw+=1.-wdif;
                    ++ncw;
				}
				hdif=host[id]-host[idv];
                if(hdif<0)hdif*=-1;
                corrh+=1.-(double)hdif;
			}

		}
		corrh/=(double)(nnodes*nh);
		if(ncw>0){
			corrw/=(double)(ncw);
		}else{
			corrw=0.;
		}

		//free allocated memory (**dxdy_circle dize depends on r)
		for(i=0; i<nnodes; ++i){
			free(dxdy[i]);
		}
		free(dxdy);

		//storing data
		fprintf(gfile->file,"%f %d %f %f %f %f %f %f %d\n",stime->Tnow,r,corrh,corrw,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,nh);
        #if (DISPLAY!=0)
		printf("t=%f r=%d corrh=%f corrw=%f wsys=%f <wi>=%f <rhoe>=%f ntot=%f nh=%d\n",stime->Tnow,r,corrh,corrw,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,nh);
        #endif
	}

	fprintf(gfile->file,"\n");
    #if (DISPLAY!=0)
	printf("\n");
    #endif

	return;
}
/********************************************************************************
*  Calculating and storing the Leinster-Cobbold diversity for the 		        *
*  microbial content in the system and for hosts based on their investment	    *
*  investments over time							                            *           
*********************************************************************************/
void diversityXt(void){
	int idh,nh,i,j,q,nbins;
	double diverh,diverm;
	double *w=NULL;
	double *zh=NULL;
	double *ph=NULL;
	double *zm=NULL;
	double *pm=NULL;

	nh=listh->usize;
	nbins=100;

	q=Qlc;

	
	/*HOSTS DIVERSITY*/
	//allocating memory
	w=(double *)malloc(sizeof(double)*nh);
	ph=(double *)calloc(nbins,sizeof(double));
	zh=(double *)calloc((nbins*nbins),sizeof(double));

	//setting the frequencies vector p (which is the normalized investment histogram)
	 buildNormHistogram(nbins,nh,w,ph);
	//calculating system average investment and frequency of each investment bin
	for(i=0; i<nh; ++i){
        idh=listh->vec[i];
        w[i]=sw[idh]/spar->micr[idh];
	}
	//setting the hosts frequency vector ph (which is the normalized investment histogram)
	buildNormHistogram(nbins,nh,w,ph);

	//setting similarities vector for hosts
	linearSimilarVec(nbins,(1./(double)(nbins-1)),zh);
	//hosts diversity index
	diverh=calcLCDiversity(nbins,q,ph,zh);
	//freeing allocated memory for host quantities
	free(zh);
	free(ph);
	free(w);
	
	/*SYSTEM MICROBIAL DIVERSITY*/
	//allocating memory
	pm=(double *)calloc(TYPES,sizeof(double));
	zm=(double *)calloc((TYPES*TYPES),sizeof(double));
	//setting system microbial frequencies vector
	for(i=0; i<TYPES; ++i){
		pm[i]=0.;
		for(j=0; j<nh; ++j){
			idh=listh->vec[j];
			pm[i]+=bac[idh*TYPES+i];
		}
		pm[i]/=mdaver->allmicr;	
	}
	//setting similarities vector for microbes
	linearSimilarVec(TYPES,(1./((double)(TYPES-1))),zm);
	//microbes diversity index
	diverm=calcLCDiversity(TYPES,q,pm,zm);
	//freeing allocated memory for host quantities
	free(zm);
	free(pm);
	//storing data	
        if(stime->Tnow==0.){
                if(gfile->file==NULL){
                        printf("You are trying to write in a file that doesn't exist.\n");
                        exit(1);
                }else{
                        fprintf(gfile->file,"#1:time 2:LCdiversity 3:wsys 4:<wi> 5:<rho_e> 6:ntot 7:nh 8:cost 9:mh 10:plr 11:mt\n");
                        #if (DISPLAY!=0)
                        printf("#1:time 2:LCdiversity 3:wsys 4:<wi> 5:<rho_e> 6:ntot 7:nh 8:cost 9:mh 10:plr 11:mt\n");
                        #endif
                }
        }
	fprintf(gfile->file,"%f %f %f %f %f %f %f %d %f %f %f %d\n",stime->Tnow,diverm,diverh,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,nh,spar->cost,spar->mh,spar->plr,MIGRATION_TYPE);
    #if (DISPLAY!=0)
	printf("t=%f diverm=%f diverh=%f wsys=%f <wi>=%f <rho_e>=%f ntot=%f nh=%d cost=%f mh=%f plr=%f MT=%d\n",stime->Tnow,diverm,diverh,mdaver->wsys,mdaver->averwi,mdaver->averhoe,mdaver->allmicr,nh,spar->cost,spar->mh,spar->plr,MIGRATION_TYPE);
    #endif

	return;
}
/*******steady state measures***********************************************************/

/****************************************************************
*  Store in @SAMPLE files the average investment		*
*  in the system as a function of the system carrying dilution	*	
*****************************************************************/
void averInvXrh(Event *event,Event *mevent){
	double rh,drh=0.05;
	double twind=stime->timewindow;	

	rh=drh;
	spar->kh=N*rh;

	fprintf(gfile->file,"#1:rh 2:<wsys> 3:<averwi> 4:<averhoe> 5:<nh> 6:<ntot> 7:nta\n");
	fflush(gfile->file);

	while(rh<=0.75){
		setCI();

		stime->saveT=stime->transtime;
		stime->Tf=stime->saveT+twind;
		
		callSysDynamics(event,mevent);

		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
			taver->taverhoe/=(double)taver->nta;
		}

		fprintf(gfile->file,"%f %f %f %f %f %f %d\n",rh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #if (DISPLAY!=0)
		printf("rh=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d",rh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #endif
		fflush(gfile->file);
		
		rh+=drh;
		spar->kh=N*rh;
	}
		
	return;
}
/************************************************************************
*  Store in @SAMPLE files the average investment			            *
*  in the system as a function of the system number of microbial	    *
*  generations per host generations, Gh					                *	
*************************************************************************/
void averInvXgh(Event *event,Event *mevent){
	int gh_max,dgh=5;
	double twind=stime->timewindow;	

	spar->gh=Gh;
	gh_max=Gh+200;

	fprintf(gfile->file,"#1:gh 2:<wsys> 3:<averwi> 4:<averhoe> 5:<nh> 6:<ntot> 7:nta\n");
	fflush(gfile->file);
	
	while(spar->gh<=gh_max){
		setCI();

		stime->saveT=stime->transtime;
		stime->Tf=stime->saveT+twind;
	
		callSysDynamics(event,mevent);
		
		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
			taver->taverhoe/=(double)taver->nta;
		}
		fprintf(gfile->file,"%d %f %f %f %f %f %d\n",spar->gh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #if (DISPLAY!=0)
		printf("gh=%d <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d",spar->gh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #endif
		fflush(gfile->file);

		spar->gh+=dgh;
	}
		
	return;
}
/************************************************************************
*  Store in @SAMPLE files the average investment			            *
*  in the system as a function of the horizontal transmission rate      *	
*************************************************************************/
void averInvXht(Event *event,Event *mevent,double htmin,double htmax){
	double dht;
	double twind=stime->timewindow;	
       
	spar->htrans=htmin;

    #if (NETWORK==0)
	fprintf(gfile->file,"#1:ht 2:<wsys> 3:<averwi> 4:<nh> 5:<ntot> 6:nta\n");
    #else
	fprintf(gfile->file,"#1:ht 2:<wsys> 3:<averwi> 4:<rhoe> 5:<nh> 6:<ntot> 7:nta\n");
    #endif
	fflush(gfile->file);

	while(spar->htrans<=htmax){
		setCI();

		stime->saveT=stime->transtime;
		stime->Tf=stime->saveT+twind;
	
		callSysDynamics(event,mevent);
		
		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
            #if (NETWORK!=0)
			taver->taverhoe/=(double)taver->nta;
            #endif
		}
        #if (NETWORK==0)
		fprintf(gfile->file,"%f %f %f %f %f %d\n",spar->htrans,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
		    printf("Stored: ht=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->htrans,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
        #else
		fprintf(gfile->file,"%f %f %f %f %f %f %d\n",spar->htrans,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
		    printf("Stored: ht=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->htrans,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
        #endif
		fflush(gfile->file);
		
		#if (NETWORK==0)
			if(spar->htrans<1e-5){
				dht=5e-6;
			}else if(spar->htrans<0.002){
				dht=1e-4;
			}else{
				dht=5e-3;
			}
		#else
			if(spar->htrans<1e-5){
				dht=5e-6;
			}else if(spar->htrans<4e-4){
				dht=1e-5;
			}else{
				dht=1e-5;
			}if(spar->htrans<1e-3){
				dht=1e-4;
			}else{
				dht=5e-3;
			}
		#endif
		spar->htrans+=dht;
	}
	
	return;
}
/************************************************************************
*  Store in @SAMPLE files the average investment			            *
*  in the system as a function of the cost factor payed by helpfull	    * 
*  bacteria								                                *	
*************************************************************************/
void averInvXcost(Event *event,Event *mevent){
    int i,nc;
	double ci,cmax,dc;
    double *cost_ttrans=NULL;
    double *cost_twind=NULL;
        
    #if (NETWORK==0)
	fprintf(gfile->file,"#1:cost 2:<wsys> 3:<averwi> 4:<nh> 5:<ntot> 6:nta\n");
    #else
	fprintf(gfile->file,"#1:cost 2:<wsys> 3:<averwi> 4:<averhoe> 5:<nh> 6:<ntot> 7:nta\n");
    #endif
	fflush(gfile->file);
	
    /*setting transition time and time window (for measures) vectors*/

	dc=0.01;
	ci=GAMMAmin;//cost lower limit for measures here
	cmax=GAMMAmax+dc;//cost upper limit for measures here
    nc=(int)((cmax-ci)/dc);//number of costs used in the measures

    cost_ttrans=(double *)malloc(sizeof(double)*nc);
    if(!cost_ttrans){
        char name_vec[20];
        sprintf(name_vec,"cost_ttrans");
        printMemAllocErrorMessage(name_vec);
        exit(1);
    }
    cost_twind=(double *)malloc(sizeof(double)*nc);
    if(!cost_twind){
        char name_vec[20];
        sprintf(name_vec,"cost_twind");
        printMemAllocErrorMessage(name_vec);
        exit(1);
    }

    createVecCostEqTimes(ci,cmax,dc,cost_ttrans,cost_twind);

    spar->cost=ci;

	for(i=0; i<nc; ++i){
		setCI();

        stime->transtime=cost_ttrans[i];
        stime->timewindow=cost_twind[i];
		stime->saveT=stime->transtime;
        stime->Tf=stime->saveT+stime->timewindow;

        stime->tinterval=max(Dt_ref,(stime->timewindow/(double)TSAMPLE));
		
		callSysDynamics(event,mevent);
	
		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
            #if (NETWORK!=0)
			taver->taverhoe/=(double)taver->nta;
            #endif
		}
        #if (NETWORK==0)
		fprintf(gfile->file,"%f %f %f %f %f %d\n",spar->cost,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
		    printf("cost=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->cost,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
        #else
		fprintf(gfile->file,"%f %f %f %f %f %f %d\n",spar->cost,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
		    printf("Stored: cost=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->cost,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
        #endif
		fflush(gfile->file);

		spar->cost+=dc;
	}

    free(cost_ttrans);
    free(cost_twind);
		
	return;
}
/************************************************************************
*  Store in @SAMPLE files the average investment			            *
*  in the system as a function of the fraction of long-range host 	    *
*  migration 								                            *	
*************************************************************************/
void averInvXplr(Event *event,Event *mevent){
	double plrmax,dp;
    
	fprintf(gfile->file,"#1:Plr 2:<wsys> 3:<averwi> 4:<averhoe> 5:<nh> 6:<ntot> 7:nta\n");
	fflush(gfile->file);
	
	plrmax=PlrMax;
	
	spar->plr=PlrMin;

	while(spar->plr<=plrmax){
		setCI();

		stime->Tnow=0.;
		stime->saveT=stime->transtime;
		stime->Tf=stime->saveT+stime->timewindow;

		callSysDynamics(event,mevent);
			
		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
			taver->taverhoe/=(double)taver->nta;
		}
		fprintf(gfile->file,"%f %f %f %f %f %f %d\n",spar->plr,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #if (DISPLAY!=0)
		printf("Stored: plr=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->plr,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #endif
		fflush(gfile->file);
		
		if(spar->plr<0.01){
			dp=0.01;
        }else if(spar->plr<0.025){
			dp=0.015;
        }else if(spar->plr<0.05){
			dp=0.025;
		}else{
			dp=0.05;
		}
		spar->plr+=dp;
	}
		
	return;
}
/************************************************************************
*  Store in @SAMPLE files the average investment			            *
*  in the system as a function of the host migration coefficient mh     *	
*************************************************************************/
void averInvXmh(Event *event,Event *mevent){
	int idmh,idmax=40;
	double mhmax;
    double *mh=NULL;
	
	mhmax=MhMax;

	mh=(double *)malloc(sizeof(double)*idmax);
	
	setMhScale(idmax,mhmax,mh);
	
	fprintf(gfile->file,"#1:Mh 2:<wsys> 3:<averwi> 4:<averhoe> 5:<nh> 6:<ntot> 7:nta\n");
	fflush(gfile->file);
       
	idmh=1;
	spar->mh=mh[0];
	while(spar->mh<=mhmax){
		setCI();

		stime->Tnow=0.;
		stime->saveT=stime->transtime;
		stime->Tf=stime->saveT+stime->timewindow;

		callSysDynamics(event,mevent);
		
		if(taver->nta>0){
			taver->tnhosts/=(double)taver->nta;
			taver->taverwi/=(double)taver->nta;
			taver->twsys/=(double)taver->nta;
			taver->tallmicr/=(double)taver->nta;
			taver->taverhoe/=(double)taver->nta;
		}
		fprintf(gfile->file,"%f %f %f %f %f %f %d\n",spar->mh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #if (DISPLAY!=0)
		printf("Stored: mh=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->mh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
        #endif
		fflush(gfile->file);

		spar->mh=mh[idmh];
		++idmh;
	}
		
	if(mh){
		free(mh);
	}
	return;
}
/************************************************************************
*               Store heatmap rhXmhX<w>                                 *
*       (cost X horizontal transm. rate X average investment)           *
*************************************************************************/
void costXhtXw(Event *event,Event *mevent){
	double dht,dc,cmax,cmin,htmax,htmin;
	double twind=stime->timewindow;	
	
    #if (NETWORK==0)
	fprintf(gfile->file,"#1:cost 2:ht 3:<wsys> 4:<averwi> 5:<nh> 6:<ntot> 7:nta\n");
    #else
	fprintf(gfile->file,"#1:cost 2:ht 3:<wsys> 4:<averwi> 5:<averhoe> 6:<nh> 7:<ntot> 8:nta\n");
    #endif
	fflush(gfile->file);
	
	cmax=0.2;
	cmin=1e-2;
	spar->cost=cmin;
	dc=cmin;
	htmin=1e-6;
	htmax=1e-2;

	while(spar->cost<=cmax){
	
		spar->htrans=htmin;
		while(spar->htrans<=htmax){
			setCI();
			stime->saveT=stime->transtime;
			stime->Tf=stime->saveT+twind;
			
			callSysDynamics(event,mevent);
		
			if(taver->nta>0){
				taver->tnhosts/=(double)taver->nta;
				taver->taverwi/=(double)taver->nta;
				taver->twsys/=(double)taver->nta;
				taver->tallmicr/=(double)taver->nta;
                #if (NETWORK==0)
				taver->taverhoe/=(double)taver->nta;
                #endif
			}
            
            #if (NETWORK==0)
			fprintf(gfile->file,"%f %f %f %f %f %f %d\n",spar->cost,spar->htrans,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
                #if (DISPLAY!=0)
			    printf("Stored: cost=%f ht=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->cost,spar->htrans,taver->twsys,taver->taverwi,taver->tnhosts,taver->tallmicr,taver->nta);
                #endif
            #else
			fprintf(gfile->file,"%f %f %f %f %f %f %f %d\n",spar->cost,spar->htrans,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
                #if (DISPLAY!=0)
			    printf("Stored: cost=%f ht=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->cost,spar->htrans,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
                #endif
            #endif
			fflush(gfile->file);
		
			if(spar->htrans<1e-5){
				dht=1e-6;
			}else if(spar->htrans<1e-4){
				dht=1e-5;
			}else if(spar->htrans<1e-3){
				dht=1e-4;
			}else if(spar->htrans<1e-2){
				dht=1e-3;
			}else{
				dht=1e-2;
			}
			spar->htrans+=dht;
		}
		fprintf(gfile->file,"\n");
        #if (DISPLAY!=0)
		printf("\n");
        #endif

		spar->cost+=dc;
	}
	
	return;
}
/************************************************************************
*               Store heatmap rhXmhX<w>                                 *
*       (Kh/N X host migration coefficient X average investment)   *
*************************************************************************/
void rhXmhXw(Event *event,Event *mevent){
	int idmh,idmax=40;
	double drh,rh,rhmax,mhmax;
	double twind=stime->timewindow;	
    double *mh=NULL;
	
	fprintf(gfile->file,"#1:rh 2:Mh 3:<wsys> 4:<averwi> 5:<averhoe> 6:<nh> 7:<ntot> 8:nta\n");
	fflush(gfile->file);
	
	drh=0.05;
	rh=drh;
	spar->kh=N*rh;
	rhmax=0.75;

	/**seting mh scale*******/
	mhmax=MhMax;
	mh=(double *)malloc(sizeof(double)*idmax);
	
	setMhScale(idmax,mhmax,mh);
	/*---*/
	
	while(rh<=rhmax){
		idmh=1;
		spar->mh=mh[0];
		while(spar->mh<mhmax){
			setCI();

			stime->saveT=stime->transtime;
			stime->Tf=stime->saveT+twind;
				
			callSysDynamics(event,mevent);

			if(taver->nta>0){
				taver->tnhosts/=(double)taver->nta;
				taver->taverwi/=(double)taver->nta;
				taver->twsys/=(double)taver->nta;
				taver->tallmicr/=(double)taver->nta;
				taver->taverhoe/=(double)taver->nta;
			}
			fprintf(gfile->file,"%f %f %f %f %f %f %f %d\n",rh,spar->mh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
			printf("Stored: rh=%f mh=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",rh,spar->mh,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
			fflush(gfile->file);

			spar->mh=mh[idmh];
			++idmh;
		}
			
		fprintf(gfile->file,"\n");

		rh+=drh;
		spar->kh=N*rh;
	}
		
	if(mh){
		free(mh);
	}
	return;
}
/************************************************************************
*               Store heatmap mhXplrX<w>asy                             *
*               *mh=migration rate coefficient                          *
*               *plr=frac. of long-range host migrations                *
*               *<w>=asymptotic average investment                      *
*************************************************************************/
void mhXplrXw(Event *event,Event *mevent){
	int idmh,idmax=40;
	double dplr,plrmax,mhmax;
    double *mh=NULL;

	dplr=0.25;
	
	mhmax=MhMax;
	
    fprintf(gfile->file,"#1:Mh 2:Plr 3:<wsys> 4:<averwi> 5:<averhoe> 6:<nh> 7:<ntot> 8:nta\n");
	fflush(gfile->file);

	/***setting mh scale**/
	mh=(double *)malloc(sizeof(double)*idmax);
	
	setMhScale(idmax,mhmax,mh);
	
    plrmax=PlrMax;
	idmh=1;
	spar->mh=mh[0];
	stime->Tf=stime->transtime+stime->timewindow;
	while(spar->mh<mhmax){
		spar->plr=PlrMin;
		while(spar->plr<=plrmax){
			setCI();
			stime->Tnow=0.;
			stime->saveT=stime->transtime;
		
			callSysDynamics(event,mevent);
			
			if(taver->nta>0){
				taver->tnhosts/=(double)taver->nta;
				taver->taverwi/=(double)taver->nta;
				taver->twsys/=(double)taver->nta;
				taver->tallmicr/=(double)taver->nta;
				taver->taverhoe/=(double)taver->nta;
			}
			fprintf(gfile->file,"%f %f %f %f %f %f %f %d\n",spar->mh,spar->plr,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #if (DISPLAY!=0)
			printf("Stored: mh=%f Plr=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f nta=%d\n",spar->mh,spar->plr,taver->twsys,taver->taverwi,taver->taverhoe,taver->tnhosts,taver->tallmicr,taver->nta);
            #endif
			fflush(gfile->file);
		
            if(spar->plr<0.05){
                dplr=0.025;
            }else{
                dplr=0.05;
            }
			
			spar->plr+=dplr;
		}
			
		fprintf(gfile->file,"\n");

		spar->mh=mh[idmh];
		++idmh;
	}
		
	if(mh){
		free(mh);
	}
	return;
}
/********************************************************
*	Display Transient results  on screen during 	*
*	during system evolution				*
*********************************************************/ 
void displayOnScreen(void){


#if (DISPLAY!=0)
	/*---steady state measures---*/
	#ifdef AVINVxRH
	    #if (NETWORK==0)
	    printf("rh=%f time=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f\n",(double)spar->kh/N,stime->Tnow,tvar->twsys/(double)taver->nta,tvar->taverwi/(double)taver->nta,taver->tnhosts/(double)taver->nta,tvar->tallmicr/(double)taver->nta);
        #else
	    printf("rh=%f time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",(double)spar->kh/N,stime->Tnow,tvar->twsys/(double)taver->nta,tvar->taverwi/(double)taver->nta,tvar->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,tvar->tallmicr/(double)taver->nta);
        #endif
	#endif
	#ifdef AVINVxGH
	    #if (NETWORK==0)
	    printf("gh=%d time=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f\n",spar->gh,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
        #else
	    printf("gh=%d time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",spar->gh,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
        #endif
	#endif

	#ifdef AVINVxMH
	printf("mh=%f time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",spar->mh,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
	#endif

	#ifdef AVINVxPlr
	printf("plr=%f time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",spar->plr,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
	#endif

	#ifdef AVINVxCOST
	    #if (NETWORK==0)
	    printf("cost=%f time=%f <wsys>=%f <averwi>=%f <nh>=%f <ntot>=%f\n",spar->cost,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
        #else
	    printf("cost=%f time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",spar->cost,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);
        #endif
	#endif

	#ifdef MHxPLRxAVINV
	printf("(Storing time) mh=%f plr=%f time=%f <wsys>=%f <averwi>=%f <averhoe>=%f <nh>=%f <ntot>=%f\n",spar->mh,spar->plr,stime->Tnow,taver->twsys/(double)taver->nta,taver->taverwi/(double)taver->nta,taver->taverhoe/(double)taver->nta,taver->tnhosts/(double)taver->nta,taver->tallmicr/(double)taver->nta);

	#endif
#endif

	return;
}
/****************************************************************************************
 *		General measuring routines that decide which one to call		*
 ****************************************************************************************/

/***************************************************
*  call routines that measure and store measures   *
*  during the time loop                            *
****************************************************/
void timeMeasures(void){

        #ifdef AVERINVxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		averInvestmentXt();
		stime->saveT=stime->Tnow+10.;
	}
        #endif

        #ifdef SAVE_CONFIG
	double interval=stime->Tf/(double)NF;
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		printf("Time of measure:%f,  ",stime->Tnow);
		save_config();
		stime->saveT=stime->Tnow+interval;
		printf("Next time:%f wsys=%f averwi=%f nh=%d\n",stime->saveT,mdaver->wsys,mdaver->averwi,mdaver->nhosts);
	}
        #endif
        #ifdef INV_DIST
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		printf("Time of measure:%f,  ",stime->Tnow);
		invDistXt();
		double interval=stime->timewindow/(double)NF;
		stime->saveT=stime->Tnow+interval;
		printf("Next time:%f\n",stime->saveT);
	}
        #endif
	#ifdef NUMHEVENTSxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		numHostEventsPerDtXt();
		stime->saveT=stime->Tnow+stime->tinterval;
	}
        #endif
	#ifdef CORRxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		spatialCorrXt();
		stime->saveT=stime->Tnow+stime->tinterval;
	}
        #endif
	#ifdef CLUSTERSxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		clustersXt();
		stime->saveT=stime->Tnow+stime->tinterval;
	}
        #endif
	#ifdef CLUSTERS_DISTxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		clustersInvDistXt();
		stime->saveT=stime->Tnow+stime->tinterval;
	}
        #endif
	#ifdef LCDIVERSxT
	if((stime->Tnow>=stime->saveT-EPS)&&(stime->Tnow<=stime->saveT+EPS)){
		diversityXt();
		stime->saveT=stime->Tnow+stime->tinterval;
	}
        #endif

        return;
}


