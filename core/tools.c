/*tools.c*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>
#include <string.h>
#include"randgen_ufrgs.h"
#include"tools.h"
/********************************************************
*                 Factorial                             *
*********************************************************/
long int factorial(int n){
	int i,fac;
	
	if(n<=1){
		fac=1;
	}else{
		fac=n;
		for(i=n-1; i>0; --i){
			fac*=i;
		}
	}
		
	return fac;
}
/********************************************************
*   Normal Distribution: calculates and returns         *
*   the probability of x in a normal distribution       *
*   with standard deviation of 1 and mean of 0          *
********************************************************/
double normalProb(double x){
        double p;

        p=exp(-x*x/2.)/sqrt(2.*Pi);

        return p;
}
/****************************************************************
*      Abramowitz and Stegun approximation to 			        *
*      the complementary cumulative distribution function       *
*      for a standart normal (and Horner's method). 		    *
*      Source: 							                        *      
*      https://www.johndcook.com/blog/normal_cdf_inverse/	    *
*****************************************************************/
double rationalApprox(double t){
	double x,c[3],d[3];

	c[0] = 2.515517;
	c[1] = 0.802853;
	c[2] = 0.010328;

	d[0] = 1.432788;
	d[1] = 0.189269;
	d[2] = 0.001308;

	x = t-((c[2]*t+c[1])*t)+c[0]/(((d[2]*t + d[1])*t + d[0])*t + 1.);

	return x;
}
/****************************************************************
*     Return a value x from the inverse cumulative 		        *
*     distribution function of a standart normal		        *
*****************************************************************/
double invNormalCDF(double p){
	double t,finvcdf;

	if(p<0.){
		t=-sqrt(-2.*log(p));
	}else{
		t=sqrt(-2.*log(1-p));
	}
	
	finvcdf=rationalApprox(t);
	
	return finvcdf;
}
/****************************************************************
*     Return the cumulative distribution function for a normal 	*
*     distribution of x						                    *
*****************************************************************/
double normalCDF(double x){
	double fcdf;

	fcdf=(1.+erf(x/sqrt(2.)))/2.;

	return fcdf;
}
/****************************************************************
*     Generate a gaussian random number                         *
*****************************************************************/
double gaussRandNum(double mean, double sigma){
        double x,y,r,nr,fac;
               	
	do{
		x=2.*FRANDOM-1.;//random number between -1 and 1
		y=2.*FRANDOM-1.;
		r=x*x+y*y;
	}while(r>1. || r==0.);
                
	fac=sigma*sqrt(-2.*log(r)/r);
                
	x=fac*x+mean;
	y=fac*y+mean;

	if(FRANDOM<0.5){
 		nr=x;
	}else{
		nr=y;
	}
	
	return nr;
}
/******************************************************************
*     Generate a gaussian random number (from a truncated dist.)  *
*******************************************************************/
double truncGaussRandNum(double mean, double sigma,double xmin,double xmax){
    double nr;

    do{//reject samples outside of the range [xmin;xmax]
        nr=gaussRandNum(mean,sigma);
    } while( nr<xmin || nr > xmax);

    return nr;
}
/****************************************************************
*     	Generate a sample of normaly distributed		        *
*     	random numbers in the range [xmin;xmax]			        *   
*****************************************************************/
void normalRandSample(double mean, double sigma,double xmin,double xmax,int sample,double *randvec){
	int numr;
    double x,y,r,fac;
               	
	numr=0;
    while(numr<sample){
        do{
			x=2.*FRANDOM-1.;//random number between -1 and 1
			y=2.*FRANDOM-1.;
			r=x*x+y*y;
		}while(r>1. || r==0.);
        fac=sigma*sqrt(-2.*log(r)/r);
                
		x=fac*x+mean;
		y=fac*y+mean;

		if((x>=xmin)&&(x<=xmax)){
			randvec[numr]=x;
			++numr;
		}
		if((numr<sample)&&(y>=xmin)&&(y<=xmax)){
			randvec[numr]=y;
			++numr;
		}
	}

    return;
}
/****************************************************************
*      Draw a random integer from a poisson distribution o      *
*      mean @lambda                                             *
*****************************************************************/
int poissonRandKnuth(double lambda){
	int k;
	double l,p,nr;

	k=0;
	p=1.;
	l=exp(-lambda);
	while(p>l){
		++k;
		nr=FRANDOM;
		p*=nr;
	}

	return k-1;
}
/************************************************************************************
*  Simple addition of an element to a list: add it at the end of the list and       *
*  increment the size of the list                                                   *
*************************************************************************************/
void listSimpleAdd(DynList *list,int add_elem){

	if((list->usize)<(list->size)){
		list->vec[list->usize]=add_elem;
		++list->usize;
	}else{
                exit(EXIT_FAILURE);
        }

	return;
}
/************************************************************************************
*  Simple subtraction of an element of a list: take the lest element of the         *
*  list and add it to the position of the element being subtracted and then         *
*  decrement the size of the list                                                   *
*************************************************************************************/
void listSimpleSub(DynList *list,int id_e){

	if(list->usize>0){
		list->vec[id_e]=list->vec[list->usize-1];
		--list->usize;
	}else{
                exit(EXIT_FAILURE);
        }

	return;
}
/***********************************************************************************
*      Add an element of a list (size=@size and currently used size=@usize).       *
*      Elements added to the part of the list being used come from the             *
*      second part of the list (elements from @usize to @size-1)                   * 
*      Def: @add_elem is the element being add to the list,@id_e is the old        *
*      position of this element (in the second part of the list)                   *  
************************************************************************************/
void listAdd(DynList *list,int add_elem,int id_e){
	int old_elem;

	if((list->usize)<(list->size)){
		old_elem=list->vec[list->usize];
		list->vec[list->usize]=add_elem;
		list->vec[id_e]=old_elem;
		++list->usize;
	}else{
        exit(EXIT_FAILURE);
    }

    return;
}
/***********************************************************************************
*      Subtract an element of a list (size=@size and currently used size=@usize).  *
*      Elements subtracted from the list are stored in the second part of the list *
*      (elements from @usize to @size-1)                                           *
*      Def: @sub_elem is the element being subtracted from the list, @id_e is the  *
*      old position of this element (in the first part of the list)                *
************************************************************************************/
void listSub(DynList *list,int sub_elem,int id_e){
	int old_elem;

	if(list->usize>0){
		old_elem=list->vec[id_e];
		list->vec[id_e]=list->vec[list->usize-1];
		list->vec[list->usize-1]=old_elem;
		--list->usize;
	}else{
        exit(EXIT_FAILURE);
    }
        
    return;
}
/****************************************************************
*	exchange 2 elements of a list of integers		            *
*****************************************************************/
void exchange(int *list, int id1, int id2){
	int old;

	old=list[id1];
	list[id1]=list[id2];
	list[id2]=old;

	return;
}
/****************************************************************
*	exchange 2 elements of a list of doubles		            *
*****************************************************************/
void exchangeF(double *list, int id1, int id2){
	double old;

	old=list[id1];
	list[id1]=list[id2];
	list[id2]=old;

	return;
}
/************************************************************************************
*    find the number of live neighbors of a specific host using the neighbors       *
*    matrix and the list of live hosts. Store live neighbors positions              *
************************************************************************************/
void searchLiveNeighbors(int sa,int idh,int *state,int **neighbors,DynList *alive_viz){
	int j,idv,ne,viz,nviz;

	nviz=0;
	ne=0;

	viz=alive_viz->size-1;//the full size of the list includes the focus site 
	for(j=0;j<viz;++j){
		idv=neighbors[idh][j];
		if(state[idv]==sa){//sa is the state alive state
			alive_viz->vec[nviz]=idv;
			++nviz;
		}else{
			alive_viz->vec[viz-1-ne]=idv;//storing empty neighboring sites at the end of each "line"
			++ne;
		}
	}
	alive_viz->vec[nviz]=idh;
	alive_viz->usize=nviz+1;

	return;
}
/************************************************************************************
*    find the number of empty sites in the neighborhood of a specific site using    * 
*    the neighbors matrix. Store the neighboring empty sites positions              *
************************************************************************************/
void searchEmptyNeighbors(int se,int idh,int *state,int **neighbors,DynList *empty_viz){
	int j,idv,ne,viz;

	ne=0;
	viz=empty_viz->size;
	for(j=0; j<viz; ++j){
		idv=neighbors[idh][j];
		if(state[idv]==se){//se is the dead state
			empty_viz->vec[ne]=idv;
			++ne;
		}
	}
	empty_viz->usize=ne;
	
	return;
}
/************************************************************************************
*    find the number of live neighbors using the neighbors matrix and               *
*    the list of live hosts. Store live neighbors positions                         *
*    If the nh*maxviz<nh/2 choose this instead (where nh is the number if live      * 
*    hosts ans maxviz in the number of neighbors)                                   *
*************************************************************************************/
void searchAllLiveNeighbors(int dead,int sites,int nh,int maxviz,int *listh,int *host,int **neighbor,int *nviz,int *list_aviz){
	int i,j,idh,idv,idv_e,ne;

	memset(nviz,0,sizeof(int)*sites);

	for(i=0; i<nh; ++i){
		idh=listh[i];
		ne=0;
		for(j=0;j<maxviz-1;++j){//position maxviz-1 is occupied by the if of the focus host
			idv=neighbor[idh][j];
			if(host[idv]!=dead){
				list_aviz[idh*sites+nviz[idh]]=idv;
				++nviz[idh];
			}else{
				idv_e=maxviz-1-ne;
				list_aviz[idh*sites+idv_e]=idv;//storing empty neighboring sites at the end of each "line"
				++ne;
			}
		}
		list_aviz[idh*sites+nviz[idh]]=idh;
		++nviz[idh];
	}

	return;
}
/************************************************************************************
*    find the number of live neighbors using the links matrix and                   *
*    the list of live hosts. Store live neighbors positions.                        *
*    If the nh*maxviz>nh/2 choose this instead (where nh is the number if live      * 
*    hosts ans maxviz in the number of neighbors)                                   *
*************************************************************************************/
void searchAllLiveLinks(int sites,int nh,int *listh,int *netlink,int *nviz,int *list_aviz){
	int i,j,idh1,idh2;

	memset(nviz,0,sizeof(int)*sites);
	for(i=0; i<nh-1; ++i){
		idh1=listh[i];
		for(j=i+1; j<nh; ++j){
			idh2=listh[j];
			if(netlink[idh1*sites+idh2]==1){
				list_aviz[idh1*sites+nviz[idh1]]=idh2;
				++nviz[idh1];
				list_aviz[idh2*sites+nviz[idh2]]=idh1;
				++nviz[idh2];
			}
		}
	}

	return;
}
/***************************************************
* Set neighbors for a square lattice network.      *
* Indexes order: neighbors[site_id][k-th neighbor] *
****************************************************/
void squareLattice(int **neighbor,int viz,int lsize){
    int i,k,sites,base;

    /*neighbors order:
     * 0=top,1=right,2=botton,3=left;
     * Diagonals:4=left-top,5=right-top,6=right-bottom,7=left-bottom */

	sites=lsize*lsize;
	k=0;
    while(k<viz){
        for(i=0; i<sites; ++i){
            base=(i/lsize)*lsize;
            switch(k){
                case 0: neighbor[i][k] = (i-lsize+sites)%sites;//up
                        break;
                case 1: neighbor[i][k]= base + (i+1)%lsize;//right
                        break;
                case 2: neighbor[i][k]= (i+lsize)%sites;//down
                        break;
                case 3: neighbor[i][k]= base + (i-1+lsize)%lsize;//left
                        break;
                case 4: neighbor[i][k]= base + (i-1+lsize)%lsize;//(left) left-up
                        neighbor[i][k]= (neighbor[i][k]-lsize+sites)%sites;//(up)
                        break;
                case 5: neighbor[i][k]= base + (i+1)%lsize;//(right) right-up
                        neighbor[i][k]=(neighbor[i][k]-lsize+sites)%sites;//(up)
                        break;
                case 6: neighbor[i][k]= base + (i+1)%lsize;//(right) right-down
                        neighbor[i][k]= (neighbor[i][k]+lsize)%sites;//(down)
                        break;
                case 7: neighbor[i][k]= base + (i-1+lsize)%lsize;//(left)  left-down
                        neighbor[i][k]= (neighbor[i][k]+lsize)%sites;//(down)
                        break;
            }
        }
        ++k;
    }

    return;
}
/****************************************************************
*	Calculates Mass Center					                    *
*****************************************************************/
double calcMassCenter(int lsize,int no, int *state,int *position,double *coord_cm){
	int i,id,xi,yi,nstate;
	double rcm;

	coord_cm[0]=0.;
	coord_cm[1]=0.;
	nstate=0;
	for(i=0; i<no; ++i){
		id=position[i];
		yi=(int)(id/lsize);
		xi=id-yi*lsize;

		coord_cm[0]+=(double)xi*state[i];
		coord_cm[1]+=(double)yi*state[i];
		nstate+=state[i];
	}
	coord_cm[0]/=(double)nstate;
	coord_cm[1]/=(double)nstate;
	
	rcm=coord_cm[0]*coord_cm[0]+coord_cm[1]*coord_cm[1];
	rcm=sqrt(rcm);

	return rcm;
}
/****************************************************************
*	Calculates Mass Center for a Homogeneous Case		*
*****************************************************************/
double calcMassCenterHomogen(int lsize,int no,int *position,double *coord_cm){
	int i,id,xi,yi;
	double rcm;

	coord_cm[0]=0.;
	coord_cm[1]=0.;
	for(i=0; i<no; ++i){
		id=position[i];
		yi=(int)(id/lsize);
		xi=id-yi*lsize;

		coord_cm[0]+=(double)xi;
		coord_cm[1]+=(double)yi;
	}
	coord_cm[0]/=(double)no;
	coord_cm[1]/=(double)no;
	
	rcm=coord_cm[0]*coord_cm[0]+coord_cm[1]*coord_cm[1];
	rcm=sqrt(rcm);

	return rcm;
}
/************************************************************************
*	Calculates Local Mass Center considering a radius of rd             *
*************************************************************************/
void calcLocalMassCenter(int lsize,int no,int rd,int *state,int *position,double **coord_cm){
	int i,id,idi,xi,yi,ll;
	int r,x,y,xl,xr,yt,yb,xmin,xmax,ymin,ymax;
	double noi;
	
	ll=lsize*lsize;
	for(i=0; i<no; ++i){
		idi=position[i];
		yi=(int)(idi/lsize);
		xi=idi-yi*lsize;
		
		xl=xi-rd;
		xr=xi+rd;
		yt=yi-rd*lsize;
		yb=yi+rd*lsize;
		
		xmin=min(xl,xr);
		xmax=xl+xr-xmin;
		ymin=min(yt,yb);
		ymax=yt+yb-ymin;

		noi=0.;
		coord_cm[i][0]=0.;
		coord_cm[i][1]=0.;
		y=ymin;
		do{
			x=xmin;
			do{
				r=(double)(x*x+y*y);
				r=sqrt(r);
				if(r<=rd){
					id=y*lsize+x;
					
					coord_cm[i][0]+=(double)x*state[id];
					coord_cm[i][1]+=(double)y*state[id];
					noi+=state[id];

				}
				++x;
			}while((x%lsize)!=xmax);
			++y;
		}while((y%ll)!=ymax);
		
		coord_cm[i][0]/=(double)noi;
		coord_cm[i][1]/=(double)noi;
	}

	return;
}
/****************************************************************
*  Calculated the average displacement per agent in a square	* 
*  lattice system of size lsize X lsize. 			            *
*  	-posi[] is a list with the agents initial position id's     *
*  	(in a linearized vector where id=y*lsize+x)		            *
*  	-posf[] is the agents final position id's		            *
*  	-na is the number of agents in the system (and the 	        *
*  	size of the lists posi[] and posf[])			            *
*								                                *
*****************************************************************/
double calcAverageHostDisplacement(int lsize,int na,int *posi,int *posf){
	int i,id,xi,xf,yi,yf,ll,xmax,xmin,ymax,ymin,dxmax,dymax;
	double rx,ry,dr,drmed;

	ll=lsize*lsize;
	dxmax=lsize/2 + 1;
	dymax=ll/2 + 1;
	drmed=0.;
	for(i=0; i<na; ++i){
		id=posi[i];
		yi=(int)(id/lsize);
		xi=id-yi*lsize;

		id=posf[i];
		yf=(int)(id/lsize);
		xf=id-yf*lsize;

		xmax=max(xi,xf);
		xmin=xi+xf-xmax;
		ymax=max(yi,yf);
		ymin=yi+yf-ymax;

		rx=(double)((xmax-xmin)%dxmax);//least horizontal distance

		ry=(double)((ymax-ymin)%dymax);//least vertical distance
		dr=rx*rx+ry*ry;
		dr=sqrt(dr);
		drmed+=dr;
	}
	drmed/=(double)na;

	return drmed;
}
/************************************************************************************************
*  Calculates the equivalent of a local mass center in an agents system structured in a 	    *
*  square lattice										                                        *
*  - r is the range considered									                                *
*  -lsize is the linear size of the square lattice						                        *
*  - pos[] is the list with the network id's of the agents (in a linearized version where       *
*  id=y*lsize+x)										                                        *
*  - na is the number of agents									                                *
*  -neighbors[{k-th neighbor}][{id}] is the array with the id's of all the neighbors of 	    *
*  each agent											                                        *
*  - state[{id}] is linearized square lattice where each element is the state of the node 	    *
*  (simplest case os 0 for empty and 1 for occupied)						                    *
*  - posc[] is the list with the id's of the state center for each agent, being set by 		    *
*  this routine											                                        * 
************************************************************************************************/
void calcAgentsCenter(int r,int na,int lsize,int nn,int *pos,int *state,int **neighbors, int *posc){
	int i,j,jmax,d,id,idk,idc,xi,yi,xr,yr,xk,yk,xc,yc;
	double sum_s,sumxs,sumys,da,angle,anglerad;

	if(r>0){
		for(i=0; i<na; ++i){
			id=pos[i];
			yi=(int)(id/lsize);
			xi=id-yi*lsize;
			sumxs=(double)xi*state[id];
			sumys=(double)yi*state[id];
			sum_s=(double)state[id];
			for(d=0; d<r; ++d){
				jmax=r*nn;
                da=360./((double)d*nn);
				angle=0.;
				for(j=0; j<jmax; ++j){
                    anglerad=((double)Pi)*(angle/180.);
                    xr=(int)((double)r*cos(anglerad));
                    yr=(int)((double)r*sin(anglerad));
                    /*boundary conditions*/
                    if(xr<0){//left
                        xk=(xi+xr+lsize)%lsize;
                    }else{//right
                        xk=(xi+xr)%lsize;
                    }
                    if(yr<0){//up
                        yk=(yi+yr+lsize)%lsize;
                    }else{//down
                        yk=(yi+yr)%lsize;
                    }

                    idk=yk*lsize+xk;

					sumxs+=(double)xk*state[idk];
					sumys+=(double)xk*state[idk];
					sum_s+=(double)state[idk];
				
					angle+=da;
				}
			}
			if(sum_s>0.){
				xc=sumxs/sum_s;
				yc=sumys/sum_s;
				idc=(int)round(yc*lsize+xc);
				posc[i]=idc;
			}else{
				posc[i]=pos[i];
			}
		}
	}else{
		for(i=0; i<na; ++i){
			posc[i]=pos[i];
		}
	}

	return;
}
/****************************************************************
*	Returns the position (in a linear representation) of 	    *
*	the upper nearest neighbor of the @id-th site in a 	        *
*	square lattice						                        *
*****************************************************************/
int nearestUpNeighbor(int id,int lsize){
	return ((id-lsize+lsize*lsize)%(lsize*lsize));
}
/****************************************************************
*	Returns the position (in a linear representation) of 	    *
*	the lower nearest neighbor of the @id-th site in a 	        *
*	square lattice						                        *
*****************************************************************/
int nearestLowerNeighbor(int id,int lsize){
	return ((id+lsize)%(lsize*lsize));
}
/****************************************************************
*	Returns the position (in a linear representation) of 	    *
*	the nearest neighbor at the right of the @id-th site 	    *
*	in a square lattice					                        *
*****************************************************************/
int nearestRightNeighbor(int id,int lsize){
	return ((id+1)%lsize);
}
/****************************************************************
*	Returns the position (in a linear representation) of 	    *
*	the nearest neighbor at the left of the @id-th site 	    *
*	in a square lattice					                        *
*****************************************************************/
int nearestLeftNeighbor(int id,int lsize){
	return ((id-1+lsize)%lsize);
}
/****************************************************************
*  		Sets a smallworld network			                    *
*****************************************************************/
int setSmallWorld(int lsize,double rfrac, int *con,int *listviz){
	int i,sites,maxcon;
	int *netlink=NULL;

	sites=lsize*lsize;

	netlink=(int *)calloc(sites*sites,sizeof(int));

	memset(con,0,sizeof(int)*sites);

	for(i=0; i<sites; ++i){
		//right
		listviz[i*sites+con[i]]=nearestRightNeighbor(i,lsize);
		netlink[i*sites+listviz[i*sites+con[i]]]=1;
		netlink[listviz[i*sites+con[i]]*sites+i]=1;
		++con[i];
		
		//up
		listviz[i*sites+con[i]]=nearestUpNeighbor(i,lsize);
		netlink[i*sites+listviz[i*sites+con[i]]]=1;
		netlink[listviz[i*sites+con[i]]*sites+i]=1;
		++con[i];

		//bottom
		listviz[i*sites+con[i]]=nearestLowerNeighbor(i,lsize);
		netlink[i*sites+listviz[i*sites+con[i]]]=1;
		netlink[listviz[i*sites+con[i]]*sites+i]=1;
		++con[i];

		//left
		listviz[i*sites+con[i]]=nearestLeftNeighbor(i,lsize);
		netlink[i*sites+listviz[i*sites+con[i]]]=1;
		netlink[listviz[i*sites+con[i]]*sites+i]=1;
		++con[i];
	}

	maxcon=networkRewiring(sites,rfrac,con,listviz,netlink);

	free(netlink);
	
	return maxcon;
}
/********************************************************************************
*	Rewires a fraction of the links of a network				                *
*********************************************************************************/
int networkRewiring(int sites,double rfrac,int *con,int *listviz,int *netlink){
	int i,k,k1,k2,id,numrewiring,iscon,ok;
	int oldnode,newnode,oldcon,maxcon;

	numrewiring=(int)(sites*rfrac/2.);

	iscon=0;
	for(i=0; i<numrewiring; ++i){
		do{
			id=(int)(FRANDOM*sites);
			oldcon=(int)(con[id]*FRANDOM);
			oldnode=listviz[id*sites+oldcon];
			newnode=(int)(FRANDOM*sites);
			if(con[oldnode]>1){
				if((newnode!=id)&&(netlink[id+newnode*sites]==0)){
					netlink[id+oldnode*sites]=0;
					netlink[oldnode+id*sites]=0;
					netlink[id+newnode*sites]=1;
					netlink[newnode+id*sites]=1;
					iscon=areNodesConnected(id,oldnode,sites,netlink);
					if(iscon==0){
						netlink[id+oldnode*sites]=1;
						netlink[oldnode+id*sites]=1;
						netlink[id+newnode*sites]=0;
						netlink[newnode+id*sites]=0;
					}
				}
			}
		}while(iscon==0);
		k1=0;
		//
		while(k1<con[oldnode]){
			if(listviz[oldnode*sites+k1]==id){
				k2=0;
				while(k2<con[oldnode]-1){
					listviz[oldnode*sites+k2]=listviz[oldnode*sites+k2+1];
					++k2;
				}
				--con[oldnode];
			}
			++k1;
		}
		ok=0;
		k=0;
		do{
			if(listviz[id*sites+k]==oldnode){
				listviz[id*sites+k]=newnode;
				listviz[newnode*sites+con[newnode]]=id;
				++con[newnode];
				ok=1;
			}
			++k;
		}while(ok==0);
	}

	maxcon=1;
	for(i=0; i<sites; ++i){
		if(con[i]>maxcon)maxcon=con[i];
	}

	return maxcon;
}
/****************************************************************
*	Connectivity testing: test if two nodes are 		        *
*	connected (directly or indirectly)			                *
*****************************************************************/
int areNodesConnected(int id1, int id2,int sites,int *netlink){
	int i,k,id,iscon=0;
	int *visited;
	DynList nextfocusites;

	visited=(int *)calloc(sites,sizeof(int));
	nextfocusites.vec=(int *)calloc(sites-1,sizeof(int));
	nextfocusites.size=sites;

	nextfocusites.usize=1;
	nextfocusites.vec[0]=id1;
	visited[id1]=1;
	i=0;
	while(i<nextfocusites.usize){
		id=nextfocusites.vec[i];
		visited[id]=1;
		if(netlink[id+id2*sites]==0){
			for(k=0; k<sites;++k){
				if((netlink[id+k*sites]==1)&&(visited[k]==0)){
					nextfocusites.vec[nextfocusites.usize]=k;
					++nextfocusites.usize;
					visited[k]=1;
				}
			}
		}else{
			iscon=1;
			i=nextfocusites.usize;
		}
		++i;
	}


	free(visited);
	free(nextfocusites.vec);
	return iscon;
}
/****************************************************************
*	Connectivity testing: test if network is fully		        *
*	connected						                            *
*****************************************************************/
int networkConnectivityTest(int sites,int *con,int **neighbor){
	int i,j,k,id0,idviz,idvizviz,numvisited,iscon=0;
	DynList nextfocusites;
	int *visited;
	
	nextfocusites.vec=(int *)calloc(sites,sizeof(int));
	nextfocusites.size=sites;
	visited=(int *)calloc(sites,sizeof(int));

	numvisited=0;
	id0=0;
	nextfocusites.usize=1;
	nextfocusites.vec[0]=id0;
	visited[id0]=1;
	for(i=0; i<nextfocusites.usize; ++i){
		id0=nextfocusites.vec[i];
		for(k=0; k<con[id0]; ++k){
			idviz=neighbor[id0][k];
			if(visited[idviz]!=1){
				visited[idviz]=1;
				++numvisited;
			}
			for(j=0; j<con[idviz]; ++j){
				idvizviz=neighbor[idviz][j];
				if(visited[idvizviz]!=1){
					nextfocusites.vec[nextfocusites.usize]=idvizviz;
					++nextfocusites.usize;
				}
			}
		}
	}
	

	free(nextfocusites.vec);
	free(visited);

	return iscon;
}
/****************************************************************
*               Set network of a complete graph           	    *
*               (without self-neighboring)                      *
*****************************************************************/
void setCompleteGraph(int **neighbor,int sites){
        int i,j,*nviz;

        nviz=(int *)calloc(sites,sizeof(int));
        memset(nviz,0,sizeof(int)*sites);

        for(i=0; i<sites-1; ++i){
                for(j=i+1; j<sites; ++j){
                        neighbor[i][nviz[i]]=j;
                        ++nviz[i];
                        neighbor[j][nviz[j]]=i;
                        ++nviz[j];
                }
        }

        free(nviz);
        return;
}
/***********************************************************
*       Set a neighbors classification vector:             *
*       clneighbor[i][j]=k: j is the k-th neighbor of i    *
************************************************************/
void classifyNeighbors(int **neighbor,int **clneighbor,int nviz,int sites){
	int i,k;

	if(neighbor!=NULL){
		for(i=0; i<sites; ++i){
			for(k=0; k<nviz; ++k){
				clneighbor[i][neighbor[i][k]]=k;
			}
		}
	}else{
		 exit(1);
	}
	
    return;
}
/********************************************************
*       Randomly select a neighbor from			        *
*       a neighbors list, from indexes 1d1 to id2-1	    *
*********************************************************/
int randNeighborID(int vec_id,int *vec,int id1,int id2,int size){
	int id_viz,idmax,idmin;

	if(id1<id2){
		idmin=id1;
		if(id2>size)id2=size;
		idmax=id2;
	}else if(id2<id1){
		idmin=id2;
		if(id1>size)id1=size;
		idmax=id1;
	}else{
		idmin=id1;
		idmax=idmin;
	}

	do{
		id_viz=(int)(FRANDOM*(idmax-idmin))+idmin;
	}while(vec[id_viz]==vec_id);

	return id_viz;
}
/*************************************************
*       Set network links between sites          *
**************************************************/
void setNetLinks(int *neighborlist,int *netlink,int *con,int sites){
    int i,j,viz;
    
    memset(netlink,0,sizeof(int)*sites*sites);
    for(i=0; i<sites; ++i){
        for(j=0; j<con[i]; ++j){
            viz=neighborlist[i*sites+j];
            netlink[i*sites+viz]=1;
            netlink[viz*sites+i]=1;
        }
    }

    return;
}
/****************************************************
* Calculates the cumulative probability vector from *
* a simple probability vector                       *
*****************************************************/
void cumulProb(int size, double *prob,double *cprob){
    int i;

	if(cprob&&prob){
        cprob[0]=prob[0];
        for(i=1; i<size; ++i){
            cprob[i]=cprob[i-1]+prob[i];
        }
	}else{
		printf("Error trying to access vectors prob or cprob in cumulProb()");
		exit(1);
	}

    return;
}
/*********************************************************
 *   return the smallest index k that satisfy vec[k]>nr  *                           
 ********************************************************/
int upperBoundStrict(double nr,double *vec, int vsize){
	int left, right,mid;
		
	left=0;
	right=vsize;
	while(left<right){
		mid=left+(right-left)/2;
		if(vec[mid]>nr){
			right=mid;
		}else{
			left=mid+1;
		}
	}

	if(left>=vsize)left=vsize-1;

	return left;
}
/*********************************************************
*         randomly selects and event (towering method):  *
*   1)calculates the cumulative probabilitities          *
*   2)Randomly selects a number between 0 and the last   *
*   element of the cumulative probability vector         *
*   3)calls the bissectionSearch routine to find the     *
*   position, in the vector, the number belongs to.      *
*********************************************************/
int selectEvent(double nr,double *event,int size){
    int id;
    double *cprob;

	cprob=(double *)calloc(size,sizeof(double));
	cumulProb(size,event,cprob);

        id=upperBoundStrict(nr, cprob, size);

	free(cprob);
        return id;
}
/***********************************************
*         randomly selects and event           *
*         using the respective cumulative      *
*         probability vector                   *
************************************************/
int selectEventCP(double nr,double *cprob,int size){
    int id;

    id=upperBoundStrict(nr, cprob, size);

	return id;
}
/***********************************************
*           Find the largest element           *
*           of a vector and returns            *
*           its position in the vector         *
************************************************/
int findMaxElement(int size,double *max_e,double *vec){
    int i,idm;

    *max_e=vec[0];
	idm=0;
        
    for(i=1; i<size; ++i){
        if(vec[i]>*max_e){
            *max_e=vec[i];
            idm=i;
        }
    }
        
    return idm;
}
/********************************************************
 * return the smallest number between the @a and @b     *
 ********************************************************/
double minNum(double a, double b){
	double min;

	if(a<=b){
		min=a;
	}else{
		min=b;
	}

	return min;
}
/****************************************************
* Create fill a vector with log spaced elements     *
* 	- range: [m0*10^(e0),mf*10^(ef)]                *
* 	- number of elements: size                      * 
 ****************************************************/
void logSpacedVec(double *vec,double e0,double ef,double m0, double mf, int size){
	int i;
	double step=(ef+log10(mf)-e0-log10(m0))/(size-1);

	for(i=0; i<size; ++i){
		vec[i]=pow(10.,(e0+log10(m0)+i*step));
	}

	return;
}
/****************************************************************
* 	Calculate the Leinster-Cobbold diversity index		        *
* 	-z is the linearized matrix of similarities between 	    *
* 	 types (zij)						                        *
* 	-p is the vector with the frequencies of each type          *
* 	-s is the number of types				                    *
* 	-q is the order of the diversity index			            *
*****************************************************************/
double calcLCDiversity(int s, int q, double *p,double *z){
	int i,j,expo;
	double diversity;
	double *zp=NULL;

	zp=(double *)malloc(sizeof(double)*s);
	if(zp==NULL){perror("malloc");	exit(1);}

	expo=q-1;
	diversity=0.;
	for(i=0; i<s; ++i){
		zp[i]=0.;
		for(j=0; j<s; ++j){
			zp[i]+=z[i*s+j]*p[j];
		}
		diversity+=p[i]*pow(zp[i],expo);
	}
	diversity=1./pow(diversity,expo);

	free(zp);
	return diversity;
}
/****************************************************************
 *      Set a similarity vector using a linear dependence	    *
 *      on the types indexes difference 			            *
 ****************************************************************/
void linearSimilarVec(int s,double a,double *zij){
	int i,j;

	for(i=0; i<s-1; ++i){
		zij[i*s+i]=1.;
		for(j=i+1; j<s ; ++j){
			zij[i*s+j]=1.-(double)(j-i)*a;
			zij[j*s+i]=1.-(double)(j-i)*a;
		}
	}

	return;
}
/********************************************************
*              Build a histogram                        *
*********************************************************/
void buildHistogram(int nbins,int vsize,double *vec,int *hist){
    int i,id;
	double binsize;

	binsize=1./(double)nbins;

    for(i=0; i<nbins; ++i){
        hist[i]=0;
    }
    for(i=0; i<vsize; ++i){
        id=(int)(vec[i]/binsize);
        ++hist[id];
    }
    
    return;
}
/********************************************************
*              Build a normalized histogram             *
********************************************************/
void buildNormHistogram(int nbins,int vsize,double *vec,double *fhist){
    int i,id;
	double binsize;

	binsize=1./(double)nbins;
    
    for(i=0; i<nbins; ++i){
        fhist[i]=0.;
    }
    for(i=0; i<vsize; ++i){
        id=(int)(vec[i]/binsize);
        fhist[id]+=1.;
    }
    for(i=0; i<nbins; ++i){
        fhist[i]/=(double)vsize;
    }

    return;
}
/********************************************************
*  calculate the root mean square of the elements	    * 
*  from index idi to index idf of a vector vec[]	    *
*********************************************************/
void calcRMSError(double *vec,int idi, int idf,double *stats){
	int i,sample;
	double aver=0., err=0.;

	if(!stats)exit(1);

	sample=idf-idi;
	if(sample>0){
        for(i=idi; i<=idf; ++i){
			aver+=vec[i];
		}
		aver/=(double)sample;
		for(i=idi; i<=idf; ++i){
			err+=(vec[i]-aver)*(vec[i]-aver);
		}
		if(err<0.){//in case is err=0, but because of numerical errors it stays as -0...
			err=0.;
		}else{
			err=sqrt(err/(double)sample);
		}
	}
	
	stats[0]=aver;
	stats[1]=err;

	return;
}
/************************************************
*  	Find square lattice circle		            *
*************************************************/
void findSLCircle(int r,int nviz,int **dxdy_circle){
	int i,nnodes;
	double angle,da,anglerad;
	
	nnodes=r*nviz;

	angle=0.;
	da=360./((double)r*nviz);
	for(i=0; i<nnodes; ++i){
		anglerad=((double)Pi)*(angle/180.);
		dxdy_circle[i][0]=(int)((double)r*cos(anglerad));
                dxdy_circle[i][1]=(int)((double)r*sin(anglerad));
		angle+=da;
	}

	return;
}
/****************************************************************
*  calculate spatial corretation for a square lattice		*
****************************************************************/
double spatialSLCorr(int lsize, int r,int nviz,double sdifmax,double *state,DynList *listh){
    int i,j,id,idx,idy,idv,idvx,idvy,nnodes,nh;
	int **dxdy_circle=NULL;
    double sdif,corr=0.;

	nh=listh->usize;
	nnodes=r*nviz;
	findSLCircle(r,nviz,dxdy_circle);

	for(i=0; i<nh; ++i){
		id=listh->vec[i];
		idy=(int)(id/lsize);
		idx=id-idy*lsize;
		for(j=0; j<nnodes; ++j){
			idvx=(idx+dxdy_circle[j][0]+lsize)%lsize;
			idvy=(idx+dxdy_circle[j][1]+lsize)%lsize;
			idv=idvx+idvy*lsize;//position id inside belonging to a square lattice circle of radius d=sqrt(dist[0]^2+dist[1]^2)
			sdif=state[id]-state[idv];
			if(sdif<0.){
				sdif=-sdif;
			}
			corr+=1.-sdif/sdifmax;
		}
	}
	corr/=(double)(nh*nviz);

	for(i=0; i<nnodes; ++i){
		free(dxdy_circle[i]);
	}
	free(dxdy_circle);

        return corr;
}
/********************************************************
*  	calculate spatial corretation for a square          *
*  	lattice type of system in 1 direction only     	    *
*  		(states 0 or 1)				                    *	
*********************************************************/
double spatialCorr1d(int dist,int id_direction,double sdifmax,double *state,int **neighbor,DynList *listh){
    int i,j,id,idv,nh;
    double sdif,corr_dir=0.;

	nh=listh->usize;

    for(i=0; i<nh; ++i){
        id=listh->vec[i];
        idv=id;
        for(j=0; j<dist; ++j){
            idv=neighbor[idv][id_direction];
        }
        sdif=state[id]-state[idv];
		if(sdif<0)sdif=-sdif;
                corr_dir+=1.-(double)sdif/sdifmax;
        
    }
	corr_dir/=(double)nh;
        
    return corr_dir;
}
/****************************************************************
*	set cluster labels (Hoshen-Kopelman algorithm) 		        *
*	using a list of occupied sites and the inverse list	        *
*	-list of occupied sites, list, is a DynList struct 	        *
*	(that contains a vector of integers,vec[], an integer 	    *
*	called usize=the number of occupied sites, and an 	        *
*	integer called size=the number of sites)		            *
*	-the first list->usize positions of the list->vec[] 	    *
*	receive the positions of the occupied sites		            *
*	-the last (list->size)-(list->usize) positions receive 	    *
*	the positions of the unoccupied sites			            *
*	-the vector ilist is the inverse list: its indexes are 	    *
*	the site positions, that go from 0 to list->size, and 	    *
*	its elements are the indexes of those positions on the 	    *
*	list of occupied sites, list->vev                           * 
*****************************************************************/
void setClusterLabelsWithList(DynList *list,int *ilist,int **neighbor,int vleft,int vup,int *labels){
	int i,nl,id,idleft,idlistleft,idup,idlistup;
	int minlb,maxlb,leftlb,uplb,lb;
	int *lblist;

	nl=list->usize;

	lblist=(int *)calloc(nl+1,sizeof(int));

	for(i=0; i<nl; ++i){
		lblist[i]=i;
		labels[i]=i+1;
	}
	lblist[nl]=nl;	
	
	for(i=0; i<nl; ++i){
		id=list->vec[i];
		
		idleft=neighbor[id][vleft];
		idlistleft=ilist[idleft];//inverse list (gives the index of idleft on @list)
		if(idlistleft<nl){
			leftlb=labels[idlistleft];
		}else{
			leftlb=0;
		}
		
		idup=neighbor[id][vup];
		idlistup=ilist[idup];
		if(idlistup<nl){
			uplb=labels[idlistup];
		}else{
			uplb=0;
		}
		
		minlb=min(leftlb,uplb);
		maxlb=leftlb+uplb-minlb;
		lb=labels[i];
		if(minlb>0){//both are occupied
			if(lb<minlb){
				lblist[maxlb]=unionFind(lb,minlb,lblist);
			}else{
				lblist[lb]=unionFind(maxlb,minlb,lblist);
				labels[i]=lblist[lb];
			}
		}else if(maxlb>0){
			labels[i]=unionFind(labels[i],maxlb,lblist);
		}
	}


	for(i=0; i<nl; ++i){
		labels[i]=find(labels[i],lblist);
		labels[i]-=1;//so the smallest label possible is 0 instead of 1
	}

	free(lblist);
	return;
}

/********************************************************
* 	Part of the Hoshen-Kopelman algorithm.		        *
*********************************************************/
int find(int x,int *lblist){
	int z,y=x;

	while(y!=lblist[y]){
		y=lblist[y];
	}

	while(x!=lblist[x]){
		z=lblist[x];
		lblist[x]=y;
		x=z;
	}

	return x;
}
/********************************************************
*       Part of the Hoshen-Kopelman algorithm.          *
*       Update the list of the list of labels, lblist:  *
*       the position with the largest label between     *
*       x and y, in @lblist, stores the smalest label.  *
*       Return the smallest label.                      *
*********************************************************/
int unionFind(int x,int y,int *lblist){
 	int x1,y1;

	x1=lblist[x];
	while(lblist[x1]!=x1){
		x1=lblist[x1];
	}
	y1=lblist[y];
	while(lblist[y1]!=y1){
		y1=lblist[y1];
	}

	if(lblist[x1]>lblist[y1]){
		lblist[x1]=lblist[y1];
	}else{
		lblist[y1]=lblist[x1];
	}

 	return lblist[y1];
 }
/****************************************************************
*  Fix cluster label order so labels are =0,1,...,n-1, 		    *
*  with n=number of clusters. To be used, if necessary, after  	*
*  the Hoshen-Kopelman algorithm (with the least label of a     * 
*  cluster being equal to the least node id in the cluster).	*
*  Returns the number of clusters.				                *
*****************************************************************/
int fixClusterLbOrder(int nid,int *labels){
	int i,maxlb,nextlb,nextminlb,mlb,mlbf,numclusters;
	int *llb;

	llb=(int *)calloc(nid,sizeof(int));

	numclusters=0;
	maxlb=0;
	for(i=0; i<nid; ++i){
		if(labels[i]==i){
			llb[i]=i;
			++numclusters;
			if(i>maxlb)maxlb=i;
		}else{
			llb[i]=-1;
		}
	}


	nextlb=2;
	nextminlb=1;
	while(nextlb<=maxlb){
		if(llb[nextlb]!=-1){//label stored in @llb[nextlb] is gonna be exchanged by the least available label less than or equal to itself
			mlb=nextminlb;
			mlbf=nextlb;
			if((llb[mlb]==mlb)&&(mlb<mlbf)){//look for the minimum available label (not in use)
				++mlb;
			}
			llb[nextlb]=mlb;
			nextminlb=mlb+1;
		}
		++nextlb;
		if(nextminlb>nextlb)printf("ERRO: nextminlb=%d > nextlb=%d\n",nextminlb,nextlb);
	}

	maxlb=0;
	for(i=0; i<nid; ++i){
		if((labels[i]<0)||(llb[labels[i]]<0)){
			printf("ERRO: labels[%d]=%d llb[%d]=%d\n",i,labels[i],labels[i],llb[labels[i]]);
		}
		labels[i]=llb[labels[i]];
		if(labels[i]>maxlb)maxlb=labels[i];
	}

	free(llb);
	return numclusters;
}
/************************************************************************
* 	Measure the average cluster size, 				                    *
* 	the related standart deviation and the size and label of the 	    *
* 	largest	cluster. Returns size of largest cluster		            *
*************************************************************************/
int calcClusterSizeStats(int nid,int ncl,int *labels,int *clsize,double *stats,ClusterMinimumID *maxclid){
	int i,averclsize,averclsize2,var;

	memset(clsize,0,sizeof(int)*ncl);
	for(i=0; i<nid; ++i){
		++clsize[labels[i]];
	}

	maxclid->sizeCL=-1;
	maxclid->whichLB=-1;
	averclsize=0.;
	averclsize2=0.;
	for(i=0; i<ncl; ++i){	
		averclsize+=clsize[i];
		averclsize2+=clsize[i]*clsize[i];
		if(clsize[i]>maxclid->sizeCL){
			maxclid->sizeCL=clsize[i];
			maxclid->whichLB=i;
		}
	}
	if(ncl>1){
		averclsize=averclsize/((double)ncl);
		averclsize2=averclsize2/((double)ncl);
		var=averclsize2-averclsize*averclsize;
		stats[0]=averclsize;
		stats[1]=sqrt(var);
	}else{
		stats[0]=clsize[0];
		stats[1]=0.;
	}

	return maxclid->sizeCL; 
}
