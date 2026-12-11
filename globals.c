/*globals.c*/
#include"tools.h"
#include"globals.h"
int arehostvarsuptodate;
int maxcon;
int *host = NULL;
int **neighbor = NULL;
int *con = NULL;
int *inverselisth = NULL;
int *lb = NULL;
ClusterFullID *maxclw =NULL;
double *rho_e = NULL;
double *bac = NULL;
double *sw = NULL;
double **costvec;
double *averinvdistcl = NULL;
DynList *listh = NULL;
DynVec *offcomp = NULL;
DynVec *avinv = NULL;
MainDynAverages *mdaver =NULL;
TimeAverages *taver= NULL;
SysParams *spar = NULL;
SysTimes *stime = NULL;
GenFile *gfile = NULL;
EvMeasures *meas = NULL;
DynList *bestwlisth = NULL;
MigMeasures *migmeas=NULL;
