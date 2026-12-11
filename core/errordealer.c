/* errordealer.c */

#include<stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/************************************************************
*   Print error message related to memory allocation        *
*************************************************************/
void printMemAllocErrorMessage(char *name_array){
    FILE *fexit;
            
    fexit=fopen("memory_allocation_error_message.txt","w");
    fprintf(fexit,"Error: It wasn't possible to allocate memory for %s.\n",name_array);
    printf("\nError: It wasn't possible to allocate memory for %s.\n",name_array);
    fclose(fexit);

    return;
}
/********************************************************************
*   Print error message: network used is the well-mixed             *
*   and user is trying to do host migration related measurements    *
*********************************************************************/
void printSimulationNetworkErrorMessage(void){
    FILE *fexit;
            
    fexit=fopen("simulation_exit_message.txt","w");
    fprintf(fexit,"Warning: you are trying to run a simulation with migration events while using a Well-Mixed network. Your attempt is futile!\n");
    printf("\nWarning: you are trying to run a simulation with migration events while using a Well-Mixed network. Your attempt is futile!\n");
    fclose(fexit);

    return;
}
/********************************************************************
*           Personalized warning message                            *
*********************************************************************/
void printWarningMessage(char *message){
    FILE *fexit;
    
    fexit=fopen("exit_message.txt","w");
    fprintf(fexit,"Warning: %s.\n",message);
    printf("\nWarning: %s.\n",message);
    fclose(fexit);

    return;
}
