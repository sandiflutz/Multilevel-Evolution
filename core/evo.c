/* evo.c */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"globals.h"
#include"randgen_ufrgs.h"
#include"tools.h"
#include"evo.h"
#include"bac.h"
#include"measures.h"
#include"errordealer.h"

/****************************************************************
*           Host reproduction rate function                    *
*****************************************************************/
double setHBrate(int id,double a,double b){

    #if (NETWORK==0)
    return (a*(1.+b*sw[id]/spar->micr[id]));
    #else
    if(rho_e[id]>0.){
        return (a*(1.+b*sw[id]/spar->micr[id]));
    }else{
        return 0.;
    }
    #endif
}
/****************************************************************
*           Host death rate function                            *
*****************************************************************/
double setHDrate(int id,double a){

    if(host[id]!=0){
        return (a*listh->usize);
    }else{
        return 0.;
    }
}
/****************************************************************
*           Probabillity of more than 1 host event in a         *
*           host time step                                      *
*****************************************************************/
double prob2EventsDth(double maxprob,double dt){
    return (1.-exp(-maxprob*dt)*(maxprob*dt+1.));
}
/****************************************************************
*     calculate microbial types frequencies for a given group	*
*     Imputs:							                        *
*     -group[]: list of hosts in group considered		        *
*     -ng: group size						                    *
*     -mfreq[]: list of the microbial types frequencies in the 	*
*     group							                            *
*****************************************************************/
void calcMicrFreqGroup(int ng,int *group,double *mfreq){
	int i,j,pos;
	double ntot;

	ntot=0.;
	for(j=0; j<TYPES; ++j){
		mfreq[j]=0.;
		for(i=0; i<ng; ++i){
			pos=group[i];//network position id of the i-th host in the list
			mfreq[j]+=bac[pos*TYPES+j];
			ntot+=bac[pos*TYPES+j];
		}
	}

	for(j=0; j<TYPES; ++j){
		mfreq[j]/=ntot;
	}	

	return;
}
/************************************************************
*       Update Host Layer Variables                         *
*************************************************************/
void updateHostVariables(void){
	int i,idh,nh;

	nh=listh->usize;

	if(!arehostvarsuptodate){
		mdaver->allmicr=0.;
		mdaver->wsys=0.;
		mdaver->averwi=0.;
		#if (NETWORK!=0)
		mdaver->averhoe=0.;
		#endif
		mdaver->nhosts=nh;

		for(i=0; i<nh; ++i){
			idh=listh->vec[i];
			mdaver->allmicr+=spar->micr[idh];
            mdaver->wsys+=sw[idh];
            mdaver->averwi+=sw[idh]/spar->micr[idh];
			#if (NETWORK!=0)
			mdaver->averhoe+=rho_e[idh];
			#endif
		}
            
        mdaver->wsys/=mdaver->allmicr;
        mdaver->averwi/=(double)mdaver->nhosts;
		#if (NETWORK!=0)
		mdaver->averhoe/=(double)mdaver->nhosts;
		#endif
		arehostvarsuptodate=1;
    }

	return;
}
/************************************************************
*       Set host birth and death rates   		            *
************************************************************/
void addTimeAverages(void){

    taver->tnhosts+=(double)mdaver->nhosts;
    taver->twsys+=mdaver->wsys;
    taver->taverwi+=mdaver->averwi;
    taver->tallmicr+=mdaver->allmicr;
    #if (NETWORK>0)
    taver->taverhoe+=mdaver->averhoe;
    #endif

	++taver->nta;

	return;
}
/************************************************************
*       Set host birth and death rates   		            *
************************************************************/
void setHostBDRates(Event *event){
    int i,idh,nh;
	double b_cte,d_cte;
	double sb=Sb;

	nh=listh->usize;//number of hosts

	b_cte=Beta/(double)spar->gh;//reproduction constant
	d_cte=setHDrate(listh->vec[0],(b_cte/((double)spar->kh)));

    event->sizeE=(2*nh);//# of possible host events (birth or death for each host)
		
    free(event->ratesE);
    event->ratesE=NULL;
	event->ratesE=(double *)malloc(sizeof(double)*event->sizeE);
	if(!event->ratesE){
        char name_vec[20];
        sprintf(name_vec,"event->ratesE");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}	
	updateHostVariables();

    //birth and death events
	for(i=0; i<nh; ++i){
		idh=listh->vec[i];
        //birth rate
        event->ratesE[i]=setHBrate(idh,b_cte,sb);
        //death rate
		event->ratesE[i+nh]=d_cte;
	}

    return;
}
/****************************************************************
*  		set host migration rates			                    *
*****************************************************************/
void setHostMigRates(Event *mevent){
    int i,nh;
	double mig_cte;

	nh=listh->usize;//number of hosts
	mig_cte=spar->mh*Beta/(double)spar->gh;
	
	mevent->sizeE=nh;
    
    free(mevent->ratesE);
    mevent->ratesE=NULL;
	
    mevent->ratesE=(double *)malloc(sizeof(double)*mevent->sizeE);
	if(!mevent->ratesE){
        char name_vec[20];
        sprintf(name_vec,"mevent->ratesE");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}

	updateHostVariables();

	for(i=0; i<nh; ++i){
		#if (MIGRATION_TYPE==0)//homogeneous host migration rate (no local component)
		mevent->ratesE[i]=mig_cte*(1.+Sb*mdaver->wsys)*(1.-mdaver->averhoe);
		#elif (MIGRATION_TYPE==1)//local component comes from the host's neighborhood available space
		int idh=listh->vec[i];//host network position
		mevent->ratesE[i]=mig_cte*(1.+Sb*mdaver->wsys)*(1.-rho_e[idh]);
		#elif (MIGRATION_TYPE==2)//local component comes from the host's investment
		int idh=listh->vec[i];//host network position
        double w=sw[idh]/spar->micr[idh];
        mevent->ratesE[i]=mig_cte*(1.+Sb*w)*(1.-mdaver->averhoe);
		#else //local component comes from both the host's investment and its neighborhood available space
		int idh=listh->vec[i];//host network position
        double w=sw[idh]/spar->micr[idh];
        mevent->ratesE[i]=mig_cte*(1.+Sb*w)*(1.-rho_e[idh]);
		#endif
	}
	
	return;
}
/****************************************************************
*       set cumulative rates for host events                    *
*****************************************************************/
void setCumulativeRates(Event *event){
	
    free(event->cprobE);
    event->cprobE=NULL;
	event->cprobE=(double *)malloc(sizeof(double)*event->sizeE);
	if(!event->cprobE){
        char name_vec[20];
        sprintf(name_vec,"event->cprobE");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}

	cumulProb(event->sizeE,event->ratesE,event->cprobE);

	return;
}
/****************************************************************
*     Set microbial frequencies for the offspring of host @idp 	*
*     Bacteria types and their frequencies are randomly        	*
*     selected using a normal distribution around the bacteria	*
*     frequencies on the parent.                               	*
*****************************************************************/
void setMicrKidsNorm(int idp, int idk){
    int i,id,ns,p;
    double nr,fk,fp,norm,*cprob=NULL;
	double std=spar->sigma;
	double *gaussample=NULL;

	gaussample = (double *)calloc(SAMPLE,sizeof(double));
	if(!gaussample){
        char name_vec[20];
        sprintf(name_vec,"gaussample");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}

	cprob=(double *)calloc(TYPES,sizeof(double));//cumulative probability for the bacteria types
	if(!cprob){
        char name_vec[20];
        sprintf(name_vec,"cprob");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	cprob[0]=bac[idp*TYPES]/spar->micr[idp];
		
	for(i=1; i<TYPES; ++i){
		cprob[i]=cprob[i-1]+bac[idp*TYPES+i]/spar->micr[idp];
	}
		
	norm=0.;
	ns=0;
	while(ns<BSAMPLES){
		nr=FRANDOM*cprob[TYPES-1];
		p=selectEventCP(nr,cprob,TYPES);
		fp=bac[idp*TYPES+p]/spar->micr[idp];
		normalRandSample(fp,std,0.,1.,SAMPLE,gaussample);
		id=(int)(FRANDOM*SAMPLE);
		fk=gaussample[id];
		bac[idk*TYPES+p]+=fk;
		norm+=fk;
		++ns;
	}

    free(cprob);
    cprob=NULL;

	sw[idk]=0.;
	for(i=0; i<TYPES; ++i){
		bac[idk*TYPES+i]*=Bacv/norm;//normalizing bac so the sum of microbes in host idk is bv
		sw[idk]+=spar->inv[i]*bac[idk*TYPES+i];//host accumulated investment
	}

	spar->micr[idk]=Bacv;

    free(gaussample);
    gaussample=NULL;
    
    return;
}
/***************************************************************
*     Set microbial frequencies for the offspring of hosr @idp *
*     Bacteria types and their frequencies are randomly        *
*     selected using a poisson distribution for the number of  *
*     bacteria types in the offspring                          *
****************************************************************/
void setMicrKidsPoiss(int idp, int idk){
    int i,t,ns,p,sample,nt;
    double nr,mean;
    int *typeslist = NULL;
    double *cprob=NULL;
        
    cprob=(double *)malloc(sizeof(double)*TYPES);//cumulative probability for the bacteria types
    
    if(!cprob){
        char name_vec[20];
        sprintf(name_vec,"cprob");
        printMemAllocErrorMessage(name_vec);
        exit(1);
    }
        
    cprob[0]=bac[idp*TYPES]/spar->micr[idp];
    for(i=1; i<TYPES; ++i){
        cprob[i]=cprob[i-1]+bac[idp*TYPES+i]/spar->micr[idp];
        bac[idk*TYPES+i]=0.;
    }
    typeslist=(int *)malloc(sizeof(int)*TYPES);//cumulative probability for the bacteria types
    if(!typeslist){
        char name_vec[20];
        sprintf(name_vec,"typeslist");
        printMemAllocErrorMessage(name_vec);
        exit(1);
    }
    nt=0;
        
    /*offspring microbial selection*/
    mean=1.;
	ns=poissonRandKnuth(mean);
	sample=(int)fmax(1.,(double)ns);
        
    ns=0;
    
    while(ns<sample){
        nr=FRANDOM*cprob[TYPES-1];
        p=selectEventCP(nr,cprob,TYPES);
        bac[idk*TYPES+p]+=(double)Bacv/sample;
        typeslist[nt]=p;
        ++nt;
        ++ns;
    }

    /*setting accumulated investment*/
    sw[idk]=0.;
    for(i=0; i<nt; ++i){
        t=typeslist[i];
        sw[idk]+=spar->inv[t]*bac[idk*TYPES+t];
    }
    
    spar->micr[idk]=Bacv;
    
        
    free(cprob);
    cprob=NULL;
        
    free(typeslist);
    typeslist=NULL;
    
    return;
}
/******************************************************
 *      birth of a new host                           *
 *****************************************************/
void hostBirth(int idp, int idk){

    host[idk]=1;
	#if (TV==0)//vertical transmission using a normal dist.
	setMicrKidsNorm(idp,idk);//set new host microbiome
	#else
	setMicrKidsPoiss(idp,idk);
	#endif

    return;
}
/******************************************************
*       death of a host                               *
*******************************************************/
void hostDeath(int idh){
    int i;

    //host[idh]=0;
    host[idh]=-1;
    for(i=0; i<TYPES; ++i){
        bac[idh*TYPES+i]=0.;
    }
	spar->micr[idh]=0.;
    sw[idh]=0.;

    return;
}
/****************************************
*	moviment of hosts:		            *
*	2 states in the network             *
*	exchange places			            *
*****************************************/
void hostMoviment(int id1,int id2){
	int i,htmp;
	double bac_tmp,micrtmp,swtmp;

	//microbiome
	for(i=0; i<TYPES; ++i){
		bac_tmp=bac[id1*TYPES+i];
		bac[id1*TYPES+i]=bac[id2*TYPES+i];
		bac[id2*TYPES+i]=bac_tmp;
	}
    micrtmp=spar->micr[id1];
    spar->micr[id1]=spar->micr[id2];
    spar->micr[id2]=micrtmp;

	//host positions
	htmp=host[id1];
	host[id1]=host[id2];
	host[id2]=htmp;

    //host accumulated investment
    swtmp=sw[id1];
    sw[id1]=sw[id2];
    sw[id2]=swtmp;

    return;
}
/************************************************
*         returns gillespie's time increment    *
************************************************/
double gillespieTime(double sumprob){
    double nr,passive_time;

	nr=FRANDOM;

    passive_time=-log(nr)/sumprob;

    return passive_time;
}
/****************************************************
*      Adjust host time step: the probability of    *
*      more than 1 host events in a host            *
*      timestep is <0.01                            *
*****************************************************/
int adjustTimeStep(double maxprob){
	int nei;
    double dt,x;

     nei=(int)(Dt_ref/dth_max)-1;
     do{
         ++nei;
         dt=Dt_ref/nei;//only dt values that generate a different number of time steps matter
         x=maxprob*dt;
     } while( (exp(-x)*(1.+x)) < 0.99 );
     
     /*the prob. of more than 2 events is 1-exp(-x)(1+x):
      *the condition is exp(-x)(1+x)>0.99*/

     stime->dth=dt;

    return nei;
}
/****************************************************************
*	Update the frequency of empty sites of the neighborhood     *
*	of a node after a change in the node's state (due to birth  *
*	or death events)                                            *
*****************************************************************/
void updateEmptySpacesAfterBD(int idh){
	int k,idviz,sign;

	if(host[idh]==1){//if site is occupied, fraction of empty sites decreases 
		sign=-1;
	}else{//otherwise, fraction of empty sites in the group increases
		sign=1;
	}

	for(k=0; k<VIZ; ++k){
		idviz=neighbor[idh][k];
		rho_e[idviz]+=(double)sign*1./VIZ;
	}

	return;
}
/****************************************************************
*	Update both the frequency of empty sites and the            *
*	reproduction rate of the nodes affected                     *
*	by an exchange of places during a host migration event      *
*****************************************************************/
void updateEmptySpacesAfterMig(int id1, int id2,Event *event){
	int nh,idl1,idl2;
    double ra,rb,da;

    ra=Beta/(double)spar->gh;
    rb=Sb;
    da=ra/((double)spar->kh);

    nh=listh->usize;

    if(host[id1]!=host[id2]){
        int k,idviz1,idviz2,idlk;
        /*if h[idi] is 1, it was 0 before migration, so neighbors of idi have their rho_e decreased by 1/VIZ
         *if it is 0 now, it was 1 before, so their rho_e increases by 1/VIZ*/
        double drhoe1=(double)(1-2*host[id1])/VIZ;//-1/VIZ or 1/VIZ
        double drhoe2=(double)(1-2*host[id2])/VIZ;

        for(k=0; k<VIZ; ++k){
            idviz1=neighbor[id1][k];
            if(idviz1!=id2){//idviz1 is the position of a neighbor of id1 (that may or may not be occupied) that didn't migrate (only state at id1 an id2 migrated)
                /*update frac. of empty spaces of idviz1*/
                rho_e[idviz1]+=drhoe1;
    
                /*update repr. rate of host idviz1*/
                if(host[idviz1]){
                    idlk=inverselisth[idviz1];
                    event->ratesE[idlk]=setHBrate(idviz1,ra,rb);
                }
            }else{//if id1 and id2 are neighboring sites
                rho_e[id1]=rho_e[id1]+(host[id1]-host[id2])/(double)VIZ;
            }
            idviz2=neighbor[id2][k];
            if(idviz2!=id1){
                /*update frac. of empty spaces of idviz2*/
                rho_e[idviz2]+=drhoe2;
                
                /*update repr. rate of host idviz2*/
                if(host[idviz2]){
                    idlk=inverselisth[idviz2];
                    event->ratesE[idlk]=setHBrate(idviz2,ra,rb);
                }
            }else{
                rho_e[id2]=rho_e[id2]+(host[id2]-host[id1])/(double)VIZ;
            }
        }
    }

    /*update reproduction rate at position id1 (if id1 is occupied)*/
    if(host[id1]){
        idl1=inverselisth[id1];
        event->ratesE[idl1]=setHBrate(id1,ra,rb);
        event->ratesE[idl1+nh]=setHDrate(id1,da);
    }
    
    /*update reproduction rate at position id2 (if id2 is occupied)*/
    if(host[id2]){
        idl2=inverselisth[id2];
        event->ratesE[idl2]=setHBrate(id2,ra,rb);
        event->ratesE[idl2+nh]=setHDrate(id2,da);
    }

    return;
}
/****************************************************************************************
*	Choose a site to migrate within a specific connection distance			            *
*****************************************************************************************/ 
int chooseMigSiteConDis(int id, int rf){
	int i,i0,k,idv,idlist,r,nlviz,viz;
	double sum_prob,sum_rhoe;
	DynList listviz;
	int *ilistviz=NULL;
	int *which_host = NULL;
	double *prob = NULL;    

	listviz.size=N;
	listviz.usize=0;
	listviz.vec=(int *)malloc(sizeof(int)*N);
	if(!listviz.vec){
        char name_vec[20];
        sprintf(name_vec,"listviz.vec");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	ilistviz=(int *)malloc(sizeof(int)*N);
	if(!ilistviz){
        char name_vec[20];
        sprintf(name_vec,"ilistviz");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	for(i=0; i<N; ++i){
		ilistviz[i]=-1;
	}

	r=0;
	nlviz=0;
	sum_rhoe=rho_e[id];
	do{
		if(nlviz==0){
			for(i=0; i<con[id]; ++i){
				viz=neighbor[id][i];
				if(ilistviz[viz]==-1){
					listviz.vec[nlviz]=viz;
					ilistviz[viz]=nlviz;
					++nlviz;
				}
			}
			i0=0;
			++r;
			listviz.usize=nlviz;
		}else if(r<rf){
			for(i=i0; i<listviz.usize; ++i){
				for(k=0; k<con[i]; ++k){
					viz=neighbor[i][k];
					 if(ilistviz[viz]==-1){
						 listviz.vec[nlviz]=viz;
						 ilistviz[viz]=nlviz;
						 ++nlviz;
						 sum_rhoe+=rho_e[viz];
					 }
				}
			}
			++r;
			i0=listviz.usize;
			listviz.usize=nlviz;
		}
	}while(r<rf);


	if(sum_rhoe==0.){//if region is fully crowded, choose randomly using uniform dist.
		idlist=(int)(FRANDOM*nlviz);
	}else{
		which_host=(int *)malloc(sizeof(int)*nlviz);
		prob=(double *)malloc(sizeof(double)*nlviz);

		sum_prob=0.;
		for(i=0; i<nlviz; ++i){
			idv=listviz.vec[i];
			which_host[i]=idv;
			prob[i]=(double)(1-host[idv])/(double)r+rho_e[idv]/((double)(r+1));
			sum_prob+=prob[i];
		}
		/*selecting a site based on prob[]*/
		for(i=0; i<nlviz; ++i){
			prob[i]/=sum_prob;
		}
		idlist=selectEvent(FRANDOM,prob,nlviz);
		
		free(prob);
        prob=NULL;
		free(which_host);
        which_host=NULL;
	}

	free(ilistviz);
    ilistviz=NULL;
	free(listviz.vec);
    listviz.vec=NULL;

	return idlist;
}
/****************************************************************************************
* 		store site network id's for host migration and				                    *
* 		the related probability of being chosen 				                        *
* 		depending on dilution.							                                *
* 		Sites included are only the one at a given				                        *
* 		distance                                                                        *	
*****************************************************************************************/
double findMigSiteswithEuclRmig(int id0,int r,int i0,int imax,double da,int *which_host,double *prob){
	int i,idf;
	int xr,yr,x0,y0,xf,yf;
	double angle,anglerad,sum_prob;

	y0=(int)(id0/L);
	x0=id0-y0*L;

	sum_prob=0.;
	angle=0.;
	for(i=i0; i<imax; ++i){
		anglerad=((double)Pi)*(angle/180.);

		xr=(int)((double)r*cos(anglerad));
		yr=(int)((double)r*sin(anglerad));
		
		/*boundary conditions*/
		if(xr<0){//left
			xf=(x0+xr+L)%L;
		}else{//right
			xf=(x0+xr)%L;
		}
		
		if(yr<0){//up
			yf=(y0+yr+L)%L;
		}else{//down
			yf=(y0+yr)%L;
		}

		/*recovering network id and calculation its prob. of being chosen based on dilution*/
		idf=yf*L+xf;
		
		which_host[i]=idf;
		prob[i]=(double)(1-host[idf])/(double)r+rho_e[idf]/((double)(r+1.));
		
		sum_prob+=prob[i];

		angle+=da;
	}

	return sum_prob;
}
/****************************************************************
*	Choose site for migration within a distance r:		        *
*	states of sites @idm and one chosen are exchanged. 	        *
*	The probability of being chosen given that a site 	        *
*	is within a distance r depends of on vacancy:		        *
*		-prob[i]=1/sumprob, if neighbor is empty,	            *
*		-prob[i]=rho_e[i]/sumprob, if site i not                *
*			empty and rho_e[i]>0 for at least	                * 
*			one of the sites being consider		                *
*		-prob[i]=1/num_sites, for all sites being 	            *
*		consider otherwise				                        *
*****************************************************************/
int chooseMigSite(int idm,int rmig){
	int i,i0,imax,idlist,id_site,nmig;
	int r,r0;
	double sum_prob,da;
	int *which_host = NULL;
	double *prob = NULL;    

	r0=1;
	nmig=0;
	for(r=1; r<=rmig; ++r){
		nmig+=VIZ*r;//number of angles to calculate the position of the sites that can be choose fo the jump
	}
	prob=(double *)malloc(sizeof(double)*nmig);
	if(!prob){
        char name_vec[20];
        sprintf(name_vec,"prob");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	which_host=(int *)malloc(sizeof(int)*nmig);
	if(!which_host){
        char name_vec[20];
        sprintf(name_vec,"which_host");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	
	sum_prob=0.;
	i0=0;
	for(r=r0; r<=rmig; ++r){
		imax=r*VIZ+i0;
		da=360./((double)r*VIZ);
		sum_prob+=findMigSiteswithEuclRmig(idm,r,i0,imax,da,which_host,prob);
		i0=imax;
	}

	/*selecting a site based on prob[]*/
	if(sum_prob>0.){
		for(i=0; i<nmig; ++i){
			prob[i]/=sum_prob;
		}
		idlist=selectEvent(FRANDOM,prob,nmig);
	}else{//if the region is fully crowded, choose randomly using uniform dist.
		idlist=(int)(FRANDOM*nmig);
	}
	id_site=which_host[idlist];
		
    free(prob);
    prob=NULL;
    free(which_host);
    which_host=NULL;
	
	return id_site;
}
/****************************************************************
*	Long-range random host migration:			                *
*	randomly choose a site for migration under the              *
*	the following constraints:				                    *
*		-its distance from the focus site (network 	            *
*		id @idm) has to be equal or larger than a 	            *
*		minimum rmin					                        *
*		-the fraction of empty sites in it 		                *
*		neighborhood has to be larger than 0.		            *
*****************************************************************/
int longRangeMigSite(int idm, int rmig,int rmin){
	int idf, ok,trials,maxtrials;
	int rx,ry,rf;
	int x0,y0,xf,yf,xmax,xmin,ymax,ymin;
	
	y0=(int)(idm/L);
	x0=idm-y0*L;
	trials=0;
	maxtrials=L;
	ok=0;
	do{
		idf=(int)(FRANDOM*N);
		yf=(int)(idf/L);
		xf=idf-yf*L;
		xmax=max(x0,xf);
		xmin=x0+xf-xmax;
		if((L-xmax+xmin)<(xmax-xmin)){//because of boundary conditions
			rx=L-xmax+xmin;
		}else{
			rx=xmax-xmin;
		}
		ymax=max(y0,yf);
		ymin=y0+yf-ymax;
		if((L-ymax+ymin)<(ymax-ymin)){//because of boundary conditions
			ry=L-ymax+ymin;
		}else{
			ry=ymax-ymin;
		}
		rf=(int)round(sqrt((rx*rx+ry*ry)));
		++trials;
		if((rf>=rmin)&&(idf!=idm)&&(rho_e[idf]>0.))ok=1;
		if(trials>maxtrials){//avoinding unending loop
			if(idf==idm){
				++maxtrials;
			}else{
				ok=1;
			}
		}
	}while(ok==0);

	return idf;
}
/************************************************
*	Dynamics for host migration events 	        *
*	that happen in a Dt_ref (=microbial	        *
*	time step)				                    *
*************************************************/
int hostMigrationDynamics(int dnumsteps,Event *mevent,Event *event){
	int i,idh,idlist,idk,idlistk,nh,nm;
	double nr,pm;
	int *listm = NULL;
	
	nh=listh->usize;
	listm=(int *)malloc(sizeof(int)*dnumsteps);
	if(!listm){
        char name_vec[20];
        sprintf(name_vec,"listm");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	
	nm=0;
	pm=mevent->cprobE[nh-1]*stime->dth;
	for(i=0; i<dnumsteps; ++i){
		nr=FRANDOM;
		if(nr<pm){
			#if (MIGRATION_TYPE==0)
			int ok=0;
			do{
				idlist=(int)(FRANDOM*nh);
				if(host[listh->vec[idlist]]==1)ok=1;
			}while(ok==0);
			#else
			int nrscaled=FRANDOM*mevent->cprobE[mevent->sizeE-1];
			idlist=selectEventCP(nrscaled,mevent->cprobE,mevent->sizeE);//selects a host for future migration
			#endif
			listm[nm]=idlist;//storing its listh's id to keep track of its state and not the physical position
			++nm;
		}
	}
	                
	for(i=0; i<nm; ++i){//host migration list
		idlist=listm[i];
		idh=listh->vec[idlist];//current position of host tagged as @idlist
	#if (NETWORK==1)
		#if (LONG_RANGE_MIG!=0)
		if(FRANDOM<spar->plr){
			idk=longRangeMigSite(idh,spar->rmigh,Rmin);
		}else{
			idk=chooseMigSite(idh,spar->rmigh);
		}
		#else
		idk=chooseMigSite(idh,spar->rmigh);
		#endif
	#else 
        idk=chooseMigSiteConDis(idh,spar->rmigh);
	#endif
		idlistk=inverselisth[idk];

		hostMoviment(idh,idk);//idh and idk change places
		
		exchange(inverselisth,idh,idk);
		exchange(listh->vec,idlist,idlistk);
        /*updating fraction of empty spaces and repr. rate of the affected hosts/nodes*/
        updateEmptySpacesAfterMig(idk,idh,event);
        /**/
	}

	if(nm>0){
        arehostvarsuptodate=0;
        updateHostVariables();
    }

	#ifdef NUMHEVENTSxT
	meas->nummh+=nm;
	#endif
	
    free(listm);
    listm=NULL;

	return nm;
}
/****************************************************************
*	Host Layer Evolution (for a time interval=Dt_ref) for	    *
*	the complete graph version				                    *
*****************************************************************/
void evolveHostCG(int dnumsteps,Event *event){
	int i,idh,idlist,ide,idk,nh,nb,nd,ne,whichE;
	double nr,nrscaled,pbd;
	int *listb = NULL;
	int *listd = NULL;
	
	nh=listh->usize;
	
	ne=N-nh;
	listb=(int *)malloc(sizeof(int)*dnumsteps);
	if(!listb){
        char name_vec[20];
        sprintf(name_vec,"listb");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	listd=(int *)malloc(sizeof(int)*dnumsteps);
	if(!listd){
        char name_vec[20];
        sprintf(name_vec,"listd");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	nb=0;
	nd=0;

	for(i=0; i<dnumsteps; ++i){
		nr=FRANDOM;
		pbd=event->cprobE[event->sizeE-1]*stime->dth;
		if(nr<pbd){
			nrscaled=FRANDOM*event->cprobE[event->sizeE-1];
			whichE=selectEventCP(nrscaled,event->cprobE,event->sizeE);
			idh=listh->vec[whichE%nh];
			if(host[idh]==1){//if chosen host is alive and the system has more than 1 host
				switch(whichE/nh){
					case 0: 
						if(ne>0){
							do{
								ide=randNeighborID(idh,listh->vec,nh,N,N);//randomly chooses an index of an empty site, stored on empty_viz.vec
								idk=listh->vec[ide];//host id of the empty site is ide'th element of empty_viz.vec
							}while(host[idk]!=0);
							hostBirth(idh,idk);//site @idk receives offspring of @idh
							listb[nb]=idk;//@idk is stored on the list of newhosts (during this time interval of Dt_ref)
							++nb;//number of new hosts
							--ne;//decreasing the number of available empty sites
							//measures	
						}
						break;
					case 1: 
                        hostDeath(idh);
						listd[nd]=idh;//list of sites that received offspring during the Dt_ref time interval
						++nd;
						break;
				}
			}
		}
	}
	                
	/*updating hosts dynamic list*/
	for(i=0; i<nb; ++i){
		nh=listh->usize;
		idh=listb[i];
		idlist=inverselisth[idh];
		exchange(inverselisth,listh->vec[nh],idh);
		exchange(listh->vec,nh,idlist);
		
		++listh->usize;
	}
	for(i=0; i<nd; ++i){
		nh=listh->usize;
		idh=listd[i];

		idlist=inverselisth[idh];
		exchange(inverselisth,idh,listh->vec[nh-1]);
		exchange(listh->vec,idlist,nh-1);
		--listh->usize;
		host[idh]=0;
	}

	if(nb+nd>0){
        arehostvarsuptodate=0;
        updateHostVariables();
    }
	
	/**************/
	#ifdef NUMHEVENTSxT
	meas->numb+=nb;
	meas->numd+=nd;
	#endif
	
    free(listb);
    listb=NULL;
    free(listd);
    listd=NULL;

	return;
}
/****************************************************************
*	Host Layer Evolution (for a time interval=Dt_ref) for	    *
*	the lattice version					                        *
*****************************************************************/
void evolveHostSL(int dnumsteps,Event *event){
	int i,idh,idlist,idk,ne,ide,nh,nb,nd,whichE;
	double nr,nrscaled,pbd;
	DynList empty_viz;
    int *listb=NULL;
    int *listd=NULL;
	
	nh=listh->usize;
	empty_viz.size=VIZ;
	#if (NETWORK==2)
	empty_viz.size=maxcon;
	#endif
	empty_viz.usize=0;
	empty_viz.vec = (int *)malloc(sizeof(int)*empty_viz.size);
	if(!empty_viz.vec){
		printf("It was not possible to allocate memory for vector empty_viz.vec.\n");
		exit(1);
	}
                
	listb=(int *)malloc(sizeof(int)*dnumsteps);
	if(!listb){
		printf("It was not possible to allocate memory for vector listb.\n");
		exit(1);
	}
	listd=(int *)malloc(sizeof(int)*dnumsteps);
	if(!listd){
		printf("It was not possible to allocate memory for vector listd.\n");
		exit(1);
	}
	nb=0;
	nd=0;

	for(i=0; i<dnumsteps; ++i){
		nr=FRANDOM;
		pbd=event->cprobE[event->sizeE-1]*stime->dth;
		if(nr<pbd){
			nrscaled=FRANDOM*event->cprobE[event->sizeE-1];
			whichE=selectEventCP(nrscaled,event->cprobE,event->sizeE);
			idh=listh->vec[whichE%nh];
			if(host[idh]==1){//if chosen host is alive and the system has more than 1 host
				switch((int)(whichE/nh)){
					case 0: //birth 
						searchEmptyNeighbors(0,idh,host,neighbor,&empty_viz);
						ne=empty_viz.usize;
						if(ne>0){
							ide=randNeighborID(idh,empty_viz.vec,0,ne,empty_viz.size);//randomly chooses the index of an empty site, stored on empty_viz.vec
							idk=empty_viz.vec[ide];//host id of the empty site, idk, is the ide-th element of empty_viz.vec
							listb[nb]=idk;//list of sites that receive offspring during the Dt_ref time interval
							++nb;
							hostBirth(idh,idk);
							//measures	
						}
						break;
					case 1: 
						listd[nd]=idh;
						++nd;
						hostDeath(idh);
						//
						break;
				}
			}
		}
	}
	                
	for(i=0; i<nb; ++i){//reproduction list
		nh=listh->usize;
		idh=listb[i];
		idlist=inverselisth[idh];
		//update lists related to positions of alive hosts
		exchange(inverselisth,listh->vec[nh],idh);
		exchange(listh->vec,nh,idlist);
		++listh->usize;
		//updating frac. of empty spaces for neighbors of the newborn
        updateEmptySpacesAfterBD(idh);
	}
	for(i=0; i<nd; ++i){//death list
		nh=listh->usize;
		idh=listd[i];
		idlist=inverselisth[idh];
		//update lists related to positions of alive hosts
		exchange(inverselisth,idh,listh->vec[nh-1]);
		exchange(listh->vec,idlist,nh-1);
		--listh->usize;
		host[idh]=0;
		//updating frac. of empty spaces for neighbors of the dead host
        updateEmptySpacesAfterBD(idh);
	}

	if(nb+nd>0){
        arehostvarsuptodate=0;
        updateHostVariables();
    }

	/**************/
	#ifdef NUMHEVENTSxT
	meas->numb+=nb;
	meas->numd+=nd;
	#endif

    free(empty_viz.vec);
    empty_viz.vec=NULL;
    free(listb);
    listb=NULL;
    free(listd);
    listd=NULL;

	return;
}
/****************************************
*          general time loop            *
*****************************************/
void callSysDynamics(Event *event, Event *mevent){
    int nh,dnumsteps,finish=0;
   
    stime->Tnow=0.;
    nh=listh->usize;

	#ifdef NUMHEVENTSxT
	meas->numb=0;
	meas->numd=0;
	meas->nummh=0;
	#endif

	arehostvarsuptodate=1;
        
    while((stime->Tnow<=stime->Tf)&&(finish==0)){
        #ifdef TMEAS
        timeMeasures();
        #endif
        #ifdef STEADY_STATE_MEAS
        if((stime->Tnow>stime->saveT-Dt_ref)&&(stime->Tnow<stime->saveT+Dt_ref)){
            addTimeAverages();
            displayOnScreen();
            stime->saveT=stime->Tnow+stime->tinterval;
        }
        #endif
		
        /*---------Evolve Host Level----------------------*/

        /*adjust host time step*/
        setHostBDRates(event);
        setCumulativeRates(event);
        dnumsteps=adjustTimeStep(event->cprobE[event->sizeE-1]);
        /**/
       
        #if (NETWORK==0)//well-mixed
        
        evolveHostCG(dnumsteps,event);
		freeVecsEvent(event);

        #else//not the well-mixed
		
        #if (IS_THERE_MIG>0)//If there are host migration events
        
        /*cumulative probability for host migration events*/
        setHostMigRates(mevent);
        setCumulativeRates(mevent);//cumulative rates for migration events
        /**/
       
        int nm=hostMigrationDynamics(dnumsteps,mevent,event);
        
        freeVecsEvent(mevent);
        /*readjust host time step if necessary (for the next BD events)*/
        if(nm>0){
            cumulProb(event->sizeE,event->ratesE,event->cprobE);
            dnumsteps=adjustTimeStep(event->cprobE[event->sizeE-1]);
        }
        #endif
		/*birth-death host events*/
        
        evolveHostSL(dnumsteps,event);
		freeVecsEvent(event);
		#endif

        nh=listh->usize;

		/*evolve microbial level*/
        evoBac(Dt_ref,stime->Tnow);

		/*update clock*/
        stime->Tnow+=Dt_ref;

		if(nh==0)finish=1;
        }

        return;
}
/****************************************
*          1 host time loop             *
*****************************************/
void callSysDynamics1H(Event *event){
    
    stime->Tnow=0.;
    
    while(stime->Tnow<=stime->Tf){
#ifdef TMEAS
        timeMeasures();
#endif
        evoBac(Dt_ref,stime->Tnow);
        stime->Tnow+=Dt_ref;
    }

    return;
}
/****************************************
*  Free allocated memory for vectors	*
*  that are part of an Event struct	*
*****************************************/ 
void freeVecsEvent(Event *event){
		
    free(event->ratesE);
    event->ratesE=NULL;

    free(event->cprobE);
    event->cprobE=NULL;

	return;
}	
