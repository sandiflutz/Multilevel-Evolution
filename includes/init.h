#ifndef INIT_H
#define INIT_H
/***********************************************************
*     allocate memory for global arrays and structs        *
*     initialize system parameters                         *
************************************************************/
void allocateMemory(void);
/*****************************************************
*   Populates Host and Microbial layer               *
*   Bacterial layer: types of bacteria               *
*   are uniformly distributed                        *
*****************************************************/
void initialStateUniD(void);
/**********************************************************
*       Populates Host and Microbial layer                *
*       Bacterial layer: frequencies of each type j       *
*       is the probability of normal                      *
*       distribution with x=(investment[j]-mean)/stdinv   *
***********************************************************/
void initialStateNormD(void);
/****************************************************************
*       Initial Condition with a central low investment         *
*       cluster in a system with high investment hosts          *
*       randomly distributed                                    *
*****************************************************************/
void initialStateCentralCluster(void);
/********************************************************
*       Populate a Node with a Host an only one         *
*       Bacteria Type                                   *
*********************************************************/
void populateHostWithSingleType(int id,int btype,double bamount);
/*****************************************************
*   Populates Host layer with a single host          *
*   Bacteria yypes are uniformly distributed         *
*****************************************************/
void initialStateSingleH(void);
/*************************************************
* Set Investments for a System with only helpers *
* (different types of helpers,  0<investment<1   *
* (paper version)                                *
**************************************************/
void setInvestmentsPaper(void);
/*************************************************
* Set Investments (0<=investment<=1)             *
**************************************************/
void setInvestments(void);
/************************************************************************
* Set Cost Vector:                                                      *
*       *Tneg=0: costvec[id_host][id_type]=cost*inv[id_type]            *
*       *Tneg>0: costvec[id_host][id_type]=cost*inv[id_type]*func       *
*************************************************************************/
void setCostVec(void);
/****************************************************************************
 *                     Set Initial Conditions                               *
 ***************************************************************************/
void setCI(void);
/****************************************************************************
*                     Build System                                          *
*****************************************************************************/
void setSystem(void);
/********************************************************
*       set to zero main variables use to measure       *
*       time averages                                   *
*********************************************************/
void initializeTimeAverages(void);
/********************************************************
*       Set System Parameters                           *
*********************************************************/
void setSysParVals(void);
#endif
