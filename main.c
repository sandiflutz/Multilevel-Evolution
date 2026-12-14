/* main.c */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"globals.h"
#include"randgen_ufrgs.h"
#include"init.h"
#include"bac.h"
#include"evo.h"
#include"measures.h"
#include"errordealer.h"
/*****************declaring routines order**************************/
void callSetSystem(void);
void freeMemory(void);
/******global variables*********************************************/
Event event;//struct for birth-death events: rates, cumulative probabilities and number of events
Event mevent;//struct for host migration events
/****************Program's Routines*****************************/
int main(void){
        
	/*setting the system*/
	callSetSystem();
	/**********/

    #if (LONG_RANGE_MIG==0)
	if(spar->plr>0.){
        char *message;
        message=(char *)malloc(sizeof(char)*100);
        sprintf(message,"long-range migration is turned off but Plr>0");
        printWarningMessage(message);
        free(message);
        exit(1);
	}
    #endif
#ifdef TMEAS
	allocateMemTM();
	if(NF==1){
		stime->saveT=stime->Tf;
	}else{
		stime->saveT=0.;
	}
	stime->Tf=TF;
	#ifdef AVERINVxT
	int i;
	for(i=0; i<SAMPLE; ++i){
        	openFiles_TM();
            callSysDynamics(&event,&mevent);
            closeFiles();
            stime->Tnow=0.;
            stime->saveT=0.;
            setCI();
	}
	#endif
	#ifdef SAVE_CONFIG	
	callSysDynamics(&event,&mevent);
	#endif
	#ifdef INV_DIST
	callSysDynamics(&event,&mevent);
	#endif
	#ifdef CORRxT
    openFiles_TM();
	callSysDynamics(&event,&mevent);
	closeFiles();
	#endif
	#ifdef CLUSTERSxT
    openFiles_TM();
	callSysDynamics(&event,&mevent);
	closeFiles();
	#endif
	#ifdef CLUSTERS_DISTxT
    openFiles_TM();
	callSysDynamics(&event,&mevent);
	closeFiles();
	#endif
	#ifdef NUMHEVENTSxT
    openFiles_TM();
	callSysDynamics(&event,&mevent);
	closeFiles();
	#endif
	#ifdef LCDIVERSxT
	int i;
	for(i=0; i<SAMPLE; ++i){
        openFiles_TM();
		callSysDynamics(&event,&mevent);
		closeFiles();
		stime->Tnow=0.;
		stime->saveT=0.;
		setCI();
	}
	#endif
	freeMemTM();
#endif
#ifdef STEADY_STATE_MEAS
	int i;
	stime->saveT=0.;
	for(i=0; i<SAMPLE; ++i){
        openFiles_ESM();
		#ifdef AVINVxRH
		averInvXrh(&event,&mevent);
		#endif
		#ifdef AVINVxGH
		averInvXgh(&event,&mevent);
		#endif
		#ifdef AVINVxHT
		averInvXht(&event,&mevent,1e-6,0.004);
		#endif
		#ifdef AVINVxCOST
		averInvXcost(&event,&mevent);
		#endif
		#ifdef AVINVxPlr
		if(LONG_RANGE_MIG==0){
            char *message;
            message=(char *)malloc(sizeof(char)*150);
			sprintf(message,"long-range migration is turned off but you want to measure avrInvXplrPlr");
            printWarningMessage(message);
            free(message);
			exit(1);
		}
		averInvXplr(&event,&mevent);
		#endif
		#ifdef AVINVxMH
		averInvXmh(&event,&mevent);
		#endif
		#ifdef RHxMHxAVINV
		rhXmhXw(&event,&mevent);
		#endif
		#ifdef MHxPLRxAVINV
		mhXplrXw(&event,&mevent);
		#endif
		#ifdef COSTxHTxAVINV
		costXhtXw(&event,&mevent);
		#endif
		closeFiles();
	}
	freeMemTM();
#endif

	freeMemory();
	return 0;
}
/******************************************
 *          set system                    *
 ******************************************/
void callSetSystem(void){

        setSystem();

        return;
}
/******************************************
* 	Clean Allocated Memory            *
*******************************************/
void freeMemory(void){

	if(host){
		free(host);
	}
	if(bac){
		free(bac);
	}
	if(sw){
		free(sw);
	}
	#if (Tneg>0)
	if(costvec){
		free(costvec);
	}
	#endif
        
	//Structs and their arrays
	if(spar->inv){
		free(spar->inv);
	}
	if(spar->micr){
		free(spar->micr);
	}
	if(spar){
		free(spar);
	}
	if(stime){
		free(stime);
	}

#if (NETWORK!=0)
	int i;
	for(i=0; i<N; ++i){
		if(neighbor[i]){
			free(neighbor[i]);
		}
	}
	#if (NETWORK==2)
	if(con){
		free(con);
	}
	#endif

	if(neighbor){
		free(neighbor);
	}

	if(rho_e){
		free(rho_e);
	}
#endif
	if(listh->vec){
		free(listh->vec);
	}
	if(inverselisth){
		free(inverselisth);
	}

	/*structs*/
	if(listh){
		free(listh);
	}

	if(mdaver){
		free(mdaver);
	}
	if(taver){
		free(taver);
	}
	#ifdef NUMHEVENTSxT
	if(meas){
		free(meas);
	}
	#endif

	return;
}
