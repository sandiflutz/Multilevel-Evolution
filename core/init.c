/* init.c */

#include<stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include"globals.h"
#include"randgen_ufrgs.h"
#include"tools.h"
#include"init.h"
#include"errordealer.h"
/***********************************************************
*     allocate memory for global arrays and structs        *
*     initialize system parameters                         *
************************************************************/
void allocateMemory(void){

	/*---Host network---*/
    host=(int *)calloc(N,sizeof(int));
	memset(host,0,sizeof(int)*N);
	
	#if (NETWORK==1)//square lattice
    int i;
	/*network array: e.g. neighbor[k][idh]=idh_viz (label of the k-th neighbor of host @idh is @idh_viz)*/
	neighbor=(int **)calloc(N,sizeof(int *));
	for(i=0; i<N; ++i){
        neighbor[i]=(int *)calloc(VIZ,sizeof(int));
    }
    #elif (NETWORK==2)//smallworld
	con=(int *)calloc(N,sizeof(int));
    #endif
	
	#if (NETWORK!=0)//not the complete graph (well-mixed) case
	/*vector rho_e[] that stores the fraction of empty nodes in the neighborhood of each node*/
	rho_e=(double *)calloc(N,sizeof(double));
	if(!rho_e){
        char name_vec[20];
        sprintf(name_vec,"rho_e[]");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
    #endif
	/*--Unormalized accumulated investment vector--*/
	sw=(double *)malloc(sizeof(double)*N);
        
	/*---Microbial abundance matrix: bac[i:host index][j:type of bacteria index]---*/
    bac=(double *)calloc(N*TYPES,sizeof(double));
	/*cost vector: proportional to the cost constant gamma*/
	#if (Tneg>0)
    costvec=(double **)calloc(N,sizeof(double *));
	for(i=0; i<N; ++i){
        costvec[i]=(double *)calloc(TYPES,sizeof(double));
	}
	#endif
	
	/**/	
	inverselisth=(int *)calloc(N,sizeof(int));
        
	/****structs****/
        
	//system parameters necessary for the equations of the microbial
        
	spar = malloc(sizeof(SysParams));
        
    if(!spar){ 
        char name_vec[20];
        sprintf(name_vec,"spar");
        printMemAllocErrorMessage(name_vec);
        exit(1);
	}
    setSysParVals();

	spar->micr=(double *)calloc(N,sizeof(double));//host microbial frequencies
	if(!spar->micr){
        char name_vec[20];
        sprintf(name_vec,"spar->micr[]");
        printMemAllocErrorMessage(name_vec);
        exit(1);
	}
	spar->inv=(double *)calloc(TYPES,sizeof(double));//vector for the investment if each bacteria type
	if(!spar->inv){
        char name_vec[20];
        sprintf(name_vec,"spar->inv[]");
        printMemAllocErrorMessage(name_vec);
        exit(1);
	}

	//system times
	stime = malloc(sizeof(SysTimes));//struct for time related parameters
    if (!stime){ 
        char name_vec[20];
        sprintf(name_vec,"stime");
        printMemAllocErrorMessage(name_vec);
        exit(1);
    }
	stime->Tnow=0.;//current time
	stime->transtime=Ttrans;//transient time
	stime->timewindow=Twin;//time window for measures
    stime->tinterval=max((Twin/(double)TSAMPLE),Dt_ref);
	stime->Tf=stime->transtime+(double)TSAMPLE*stime->tinterval;//final time
	stime->dth=Dt_ref;//time interval for the microbial level (fixed)

	//lists structs

    listh = malloc(sizeof(DynList));//struct for the list of hosts
    if(!listh){ 
        char name_vec[20];
        sprintf(name_vec,"listh");
        printMemAllocErrorMessage(name_vec);
        exit(1);
	}
    listh->vec = (int *)calloc(N,sizeof(int));//stores the network position of each host and empty spaces
	if(!listh->vec){
        char name_vec[20];
        sprintf(name_vec,"listh->vec[]");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
    listh->size=N;
    listh->usize=0;//current number of hosts
	//first @listh->usize elements of @listh->vec[] store the network position of the hosts, the rest of the list store the position of the empty nodes

	//Main System Averages struct
	mdaver = malloc(sizeof(MainDynAverages));
	if(!mdaver){
        char name_vec[20];
        sprintf(name_vec,"mdaver");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	//Main Time Averages struct
	taver = malloc(sizeof(TimeAverages));
	if(!taver){
        char name_vec[20];
        sprintf(name_vec,"taver");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	//
	#ifdef NUMHEVENTSxT
	meas = malloc(sizeof(EvMeasures));
    if(!meas){ 
        char name_vec[20];
        sprintf(name_vec,"meas");
        printMemAllocErrorMessage(name_vec);
		exit(1);
	}
	#endif

       	return;
}
/*****************************************************
*   Populates Host and Microbial layer               *
*   Bacterial layer: types of bacteria               *
*   are uniformly distributed                        *
*****************************************************/
void initialStateUniD(void){
    int i,j,pos,nh,ne;
    double norm,p_oc;
#if (NETWORK!=0)//not well-mixed
    int k,idviz;
#endif

    for(i=0; i<N; ++i){
		listh->vec[i]=0;
		inverselisth[i]=0;
		sw[i]=0.;
		#if (NETWORK!=0)//not well-mixed
		rho_e[i]=0.;
		#endif
	}

	p_oc=(double)H0/N;
       
    nh=0;
    ne=0;
	for(i=0; i<N; ++i){
		if(FRANDOM<p_oc){
            host[i]=1;
			listh->vec[nh]=i;
			inverselisth[i]=nh;
			++nh;
			spar->micr[i]=Bac0;
            norm=0.;
            for(j=0; j<TYPES; ++j){
                bac[i*TYPES+j]=FRANDOM;
                norm+=bac[i*TYPES+j];
            }
            for(j=0; j<TYPES; ++j){
                bac[i*TYPES+j]*=Bac0/norm;
                sw[i]+=spar->inv[j]*bac[i*TYPES+j];
            }
        }else{
			host[i]=0;
			listh->vec[N-1-ne]=i;//empty sites are stored at the end of the list of hosts;
			inverselisth[i]=N-1-ne;
			++ne;
			for(j=0; j<TYPES; ++j){
				bac[i*TYPES+j]=0.;
			}
			spar->micr[i]=0.;
			#if (NETWORK==1)//square lattice
			for(k=0; k<VIZ; ++k){
				idviz=neighbor[i][k];
				rho_e[idviz]+=1./VIZ;
			}
			#endif
			#if (NETWORK==2)//smallworld
			for(k=0; k<con[i]; ++k){
				idviz=neighbor[i][k];
				rho_e[idviz]+=1./con[i];
			}
			#endif
		}
    }

	listh->usize=nh;
	
	/*-investment and crowdness related variables-*/
	mdaver->averwi=0.;//average host accumulated investment (i=0: all hosts; i=1:only free hosts)

    #if (NETWORK>0)
	mdaver->averhoe=0.;//average fraction of empty neighboring nodes in the host population
    #endif
	mdaver->nhosts=nh;//number of hosts

	for(i=0; i<nh;++i){
		pos=listh->vec[i];
		mdaver->averwi+=sw[pos];
        #if (NETWORK>0)
		mdaver->averhoe+=rho_e[pos];
        #endif
	}
	mdaver->allmicr=mdaver->nhosts*Bac0;//system microbial abundance
	mdaver->averwi/=mdaver->allmicr;
	mdaver->wsys=mdaver->averwi;//system accumulated investment
    #if (NETWORK>0)
	mdaver->averhoe/=(double)mdaver->nhosts;
    #endif
        
    return;
}
/************************************************************
* 	Populates Host and Microbial layer                      *
* 	Bacterial layer: frequencies of each type j             *
* 	is the probability of normal                            *
* 	distribution with x=(investment[j]-mean)/stdinv         *
*************************************************************/
void initialStateNormD(void){
    int i,j,pos,nh=0,ne=0;
    double x,*bacinit,fw;
    double norm,p_oc;
	#if (NETWORK!=0)//not well-mixed
	int k,idviz;
	#endif

	bacinit=(double *)calloc(TYPES,sizeof(double));
	
    /*setting initial bacteria dist.: the same for every host*/	
	norm=0.;
	for(j=0; j<TYPES; ++j){
		x=(spar->inv[j]-MEANinv0)/STDinv0;
		bacinit[j]=normalProb(x);
		norm+=bacinit[j];//for normalization
	}
    fw=0.;
	for(j=0; j<TYPES; ++j){
		bacinit[j]*=Bac0/norm;
        fw+=spar->inv[j]*bacinit[j];
	}

    /**/
    for(i=0; i<N; ++i){
		listh->vec[i]=0;
		inverselisth[i]=0;
		sw[i]=fw;
        spar->micr[i]=Bac0;
		#if (NETWORK!=0)//not well-mixed
		rho_e[i]=0.;
		#endif
	}

	p_oc=(double)H0/N;
        
    for(i=0; i<N; ++i){
        if(FRANDOM<p_oc){//populating the network with only ~kh hosts (which is the carrying capacity in the birth_rate/death_rate sense)
            host[i]=1;
            listh->vec[nh]=i;//live hosts labels are stored at the beginning of list of hosts
			inverselisth[i]=nh;
			++nh;
			spar->micr[i]=Bac0;
			for(j=0; j<TYPES; ++j){
				bac[i*TYPES+j]=bacinit[j];
			}
        }else{
            host[i]=0;
			listh->vec[N-1-ne]=i;//empty sites are stored at the end of the list of hosts
			inverselisth[i]=N-1-ne;
			++ne;
			for(j=0; j<TYPES; ++j){
				bac[i*TYPES+j]=0.;
			}
			spar->micr[i]=0.;
            sw[i]=0.;
			#if (NETWORK==1)//square lattice
			for(k=0; k<VIZ; ++k){
				idviz=neighbor[i][k];
				rho_e[idviz]+=1./VIZ;
			}
			#endif
			#if (NETWORK==2)//smallworld
			for(k=0; k<con[i]; ++k){
				idviz=neighbor[i][k];
				rho_e[idviz]+=1./con[i];
			}
			#endif
		}
    }

	listh->usize=nh;
	
	/*-investment and crowdness related variables-*/
	mdaver->averwi=0.;
    #if (NETWORK>0)
	mdaver->averhoe=0.;
    #endif
	mdaver->nhosts=nh;

	for(i=0; i<nh;++i){
		pos=listh->vec[i];
		mdaver->averwi+=sw[pos];
        #if (NETWORK>0)
		mdaver->averhoe+=rho_e[pos];
        #endif
	}
	mdaver->allmicr=mdaver->nhosts*Bac0;
	mdaver->averwi/=mdaver->allmicr;
	mdaver->wsys=mdaver->averwi;
    #if (NETWORK>0)
	mdaver->averhoe/=(double)mdaver->nhosts;
    #endif

	free(bacinit);
    return;
}
/****************************************************************
* 	Initial Condition with a central low investment		        *
* 	cluster in a system with high investment hosts		        *
* 	randomly distributed					                    *
*****************************************************************/
void initialStateCentralCluster(void){
	int i,j,id,imax,pos,nintrud,nh=0,ne=0;
	int x0,y0,xr,yr,xf,yf,r,radius;
    double p_oc,da,anglerad,angle;
    #if (NETWORK>0)
    int viz;
    #endif

	radius=R_CCL;

	for(i=0; i<N; ++i){
		listh->vec[i]=0;
		inverselisth[i]=0;
		host[i]=0;
		for(j=0; j<TYPES; ++j){
			bac[i*TYPES+j]=0.;
		}
		spar->micr[i]=0.;
        #if (NETWORK>0)
		rho_e[i]=0.;
        #endif
        sw[i]=0.;
	}
	//central cluster with low investment
	id=(int)(L/2)+(int)(L/2)*L;//site in the center of the lattice
	populateHostWithSingleType(id,0,Bac0);
	nintrud=1;
	
	listh->vec[id]=nh;
	inverselisth[nh]=id;
	++nh;

	y0=(int)(id/L);
    x0=id-y0*L;
	for(r=1; r<=radius; ++r){
        imax=r*VIZ;
        da=360./((double)r*VIZ);
		angle=0.;
		for(i=0; i<imax; ++i){
			anglerad=((double)Pi)*(angle/180.);
			//xr=(int)(round((double)r*cos(anglerad)));
			xr=(int)((double)r*cos(anglerad));
			//yr=(int)(round((double)r*sin(anglerad)));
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
			/*recovering network id*/
            id=yf*L+xf;

			populateHostWithSingleType(id,0,Bac0);
			listh->vec[nh]=id;
			inverselisth[id]=nh;
			++nh;
			++nintrud;
               
            angle+=da;
		}

	}

	nh=VIZ*r+1;

	//rest of the lattice

	p_oc=(double)(H0-nintrud)/N;
    for(i=0; i<N; ++i){
        if(host[i]==0){
            if(FRANDOM<p_oc){
                populateHostWithSingleType(i,(TYPES-1),Bac0);
				listh->vec[nh]=id;//@id goes to the list of occupied nodes
				inverselisth[id]=nh;
				++nh;
			}else{
				listh->vec[N-1-ne]=i;//empty sites are stored at the end of the list of hosts
				inverselisth[i]=N-1-ne;
				++ne;
                #if (NETWORK>0)
				for(j=0; j<VIZ; ++j){
					viz=neighbor[i][j];
					rho_e[viz]+=1./VIZ;
				}
                #endif
			}			
		}
	}
	
	listh->usize=nh;

	/*-investment and crowdness related variables-*/
	mdaver->averwi=0.;
    #if (NETWORK>0)
	mdaver->averhoe=0.;
    #endif
	mdaver->nhosts=nh;

	for(i=0; i<nh;++i){
		pos=listh->vec[i];
		mdaver->averwi+=sw[pos];
        #if (NETWORK>0)
		mdaver->averhoe+=rho_e[pos];
        #endif
	}
	mdaver->allmicr=mdaver->nhosts*Bac0;
	mdaver->averwi/=mdaver->allmicr;
	mdaver->wsys=mdaver->averwi;
    #if (NETWORK>0)
	mdaver->averhoe/=(double)mdaver->nhosts;
    #endif
	
	return;
}
/********************************************************
*	Populate a Node with a Host an only one 	        *
*	Bacteria Type					                    *
*********************************************************/
void populateHostWithSingleType(int id,int btype,double bamount){
	host[id]=1;
	spar->micr[id]=bamount;
	bac[id*TYPES+btype]=bamount;//bacteria type 0 is the only one present in host @id

	sw[id]=spar->inv[btype]*bac[id*TYPES+btype];

	return;
}
/*****************************************************
*   Populates Host layer with a single host          *
*   Bacteria types are uniformly distributed         *
*****************************************************/
void initialStateSingleH(void){
    int i,j;
    double norm;

        
	for(i=0; i<N; ++i){
		for(j=0; j<TYPES; ++j){
			bac[i*TYPES+j]=0.;
		}
		spar->micr[i]=0.;
        sw[i]=0.;
	}
	
	host[0]=1;
	spar->micr[0]=Bac0;
	norm=0.;
    for(i=0; i<TYPES; ++i){
        bac[i]=FRANDOM;
        norm+=bac[i];
    }
    for(i=0; i<TYPES; ++i){
        bac[i]*=Bac0/norm;
        sw[0]+=spar->inv[i]*bac[i];
    }

    for(i=0; i<N; ++i){
        listh->vec[i]=i;
        inverselisth[i]=i;
    }

	listh->usize=1;

    return;
}
/*************************************************
* Set Investments (-wmin<=investment<=1)         *
* (same as the paper version when TYPES=2,       *
* with 1 neutral and 1 positive)                 *
**************************************************/
void setInvestments(void){
    int i,neutral,ty_maior;
	double dty;

#if(Tpos>=Tneg)
	ty_maior=Tpos;
#else 
	ty_maior=Tneg;
#endif
	dty=1./ty_maior;
	neutral=TYPES-Tpos-Tneg;/*=0 if there is no neutral type and =1 otherwise*/
	for(i=0; i<Tneg; ++i){
		spar->inv[i]=(double)(i-Tneg)/ty_maior;
	}
	for(i=Tneg; i<=Tpos+Tneg; ++i){
		spar->inv[i]=(double)(i-Tneg)/ty_maior + dty*(1.-(double)neutral);/*if there is a neutral type, its index is i=Tneg, and inv[Tneg]=0.. otherwise this is the index 
										   *if there is no neutral type, index i=Tneg is the index of the first positive type, and its investiment is inv[Tneg]=dty*/
	}

    return;
}
/************************************************************************
*   Set Cost Vector:                                                    *
* 	costvec[id_host][id_type]=cost*inv[id_type]*func    (Tneg>0)	    *
*************************************************************************/
void setCostVec(void){
	int i,j;

	/*stting cost vector*/

	for(i=0; i<N; ++i){
		for(j=0; j<TYPES; ++j){
			costvec[i][j]=spar->cost*spar->inv[j];
		}
	}

	return;
}
/****************************************************************************
 *                     Set Initial Conditions                               *
 ***************************************************************************/
void setCI(void){

    stime->dth=Dt_ref;
	stime->Tnow=0.;
	/*setting investment vector*/
	setInvestments();
	initializeTimeAverages();
	/*setting initial state (alive hosts and bacteria abundances)*/
	#if (CI==0)//uniform distribution
    initialStateUniD();
	#elif(CI==1)//frequencies come from normal distribution
    initialStateNormD();
	#elif(CI==2)//single host
    initialStateSingleH();
	#else//low investment centra cluster in a high investment system
    initialStateCentralCluster();
	#endif
	#if (Tneg>0)
	setCostVec();
	#endif
	
	arehostvarsuptodate=1;
	return;
}
/****************************************************************************
*                       Build System                                        *
*****************************************************************************/
void setSystem(void){
        
    (void)start_randomic(0);

	/*Allocating memory*/
	allocateMemory();

	/*setting hosts network*/	
	#if(NETWORK==1)
    squareLattice(neighbor,VIZ,L);//from tools
	#elif(NETWORK==2)
    int i,k,*listviz;
    listviz=(int *)calloc(N*N,sizeof(int));
    maxcon=setSmallWorld(L,Psw,con,listviz);

    neighbor=(int **)calloc(N,sizeof(int *));
	
    for(i=0; i<N; ++i){
        neighbor[i]=(int *)calloc(maxcon,sizeof(int));
        for(k=0; k<con[i]; ++k){
            neighbor[i][k]=listviz[i*N+k];
        }
    }
    free(listviz);
	#endif

	/*setting initial state (alive hosts and bacteria abundances)*/
	setCI();

	return;
}
/********************************************************
*  	set to zero main variables use to measure	        * 
*  	time averages					                    *
*********************************************************/
void initializeTimeAverages(void){

	taver->nta=0;
	taver->tnhosts=0;
	taver->taverwi=0.;
	taver->twsys=0.;
	taver->taverhoe=0.;
	taver->tallmicr=0.;

	return;
}
/********************************************************
*       Set System Parameters                           *
*********************************************************/
void setSysParVals(void){

     spar->kh=K_H;//host carrying capacity
     spar->gh=Gh;//number of microbial generations per host generation
     spar->rmigh=Rmh;//host maximum migration distance
     spar->plr=Plr;//fraction of long-range migrations for hosts
     spar->mh=Mh;//host migration coefficient for tunning the host migration rate
     spar->kbac=K_bac;//host microbial carrying capacity
     spar->mu=Mu;//microbial mutation rate
     spar->cost=Gamma;//investment microbial cost
     spar->htrans=Theta;//horizontal transmission rate
     spar->sigma=SIGMA;

    return;
}
