#ifndef ERR_DEALER
#define ERR_DEALER
/************************************************************
*   Print error message related to memory allocation        *
*************************************************************/
void printMemAllocErrorMessage(char *name_array);
/********************************************************************
*   Print error message: network used is the well-mixed             *
*   and user is trying to do host migration related measurements    *
*********************************************************************/
void printSimulationNetworkErrorMessage(void);
/********************************************************************
*           Personalized warning message                            *
*********************************************************************/
void printWarningMessage(char *message);
#endif
