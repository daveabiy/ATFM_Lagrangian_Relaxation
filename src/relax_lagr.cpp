/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*                  This file is part of the program and library             */
/*         SCIP --- Solving Constraint Integer Programs                      */
/*                                                                           */
/*    Copyright (C) 2002-2020 Konrad-Zuse-Zentrum                            */
/*                            fuer Informationstechnik Berlin                */
/*                                                                           */
/*  SCIP is distributed under the terms of the ZIB Academic License.         */
/*                                                                           */
/*  You should have received a copy of the ZIB Academic License              */
/*  along with SCIP; see the file COPYING. If not visit scipopt.org.         */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file   relax_lagr.c
 * @ingroup OTHER_CFILES
 * @brief  lagr relaxator
 * @author Dawit Hailu  
 */

/*---+----1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2*/
//I'm gonna write this, just to check if it will upload right or not :) 
//what's up bro, this is just to check if i can pull it on git. 
//it worked buddy. now time to push it
#include <assert.h>
#include <string.h>
#include <chrono>
#include <iostream>
#include <math.h>


#include "relax_lagr.h"
#include "scip/scipdefplugins.h"
#include "scip/scip.h"
#include "scip/cons_countsols.h"
#include "scip/heur_undercover.h"

#include "probdata_lagr.h"
#include "vardata_lagr.h"




#define RELAX_NAME             "lagr"
#define RELAX_DESC             "relaxator"
#define RELAX_PRIORITY         536870911
#define RELAX_FREQ             0
#define RELAX_INCLUDESLP       FALSE   
#define RELAX_TIMING           SCIP_RELAXTIMING_BEFORENODE

/*
 * Data structures
 */

/* TODO: fill in the necessary relaxator data */

/** relaxator data */
struct SCIP_RelaxData

{
   SCIP_SOL* sol;         /**current solution(working solution)*/
   SCIP_VARDATA* vardata;
   
   int* bestsolvals;
   int* feasol;
   
   SCIP_Real lowerbound;

};

struct SCIP_VarData
{
   SCIP_VAR*                        var;
   SCIP_CONS**                      VarConss;
   int                              nVarConss;
   SCIP_CONS**                      VarSlotConss;                   /**<contains all slot constraints containing the variable */
   int                              NVarInBadConss;                 /**<number of slot constraints the variable is occuring in*/  
   SCIP_Real                        varquotient;
   int*                              consids;
   int*                              varids;
   int                              varindex;
};


/** destructor of relaxator to free user data (called when SCIP is exiting) */
static
SCIP_DECL_RELAXFREE(relaxFreelagr)
{  /*lint --e{715}*/
   SCIPerrorMessage("start executing lagr\n");
   SCIP_RELAXDATA* relaxdata;
   relaxdata = SCIPrelaxGetData(relax);
   SCIPfreeBlockMemory(scip, &relaxdata);
   SCIPrelaxSetData(relax,NULL);
   
   
   return SCIP_OKAY;
}

/** initialization method of relaxator (called after problem was transformed) */

int SCIPvardataGetNVarInBadConss(
	SCIP_VARDATA* vardata     /**< variable data */
)
 {
    return vardata->NVarInBadConss;
 }

int* SCIPvardataGetvarids(
	SCIP_VARDATA* vardata     /**< variable data */
)
 {
    return vardata->varids;
 }

int SCIPvardatagetVarindex(
   SCIP_VARDATA* vardata
){
   return vardata->varindex;
}


static
SCIP_DECL_RELAXINIT(relaxInitlagr)
{  /*lint --e{715}*/
   
   // SCIP* relaxscip;
   // SCIP_HASHMAP* varmap;
   // SCIP_HASHMAP* consmap;
   // SCIP_CONS** conss;
   // SCIP_PROBDATA* probdata;
   // SCIP_VARDATA* vardata;

   // SCIP_Real relaxval;
   // SCIP_Bool valid;
   // int nconss;
   // int i;
   // int counter;
   // int id;


   // // *lowerbound = -SCIPinfinity(scip);
   // // *result = SCIP_DIDNOTRUN;

   // /* we can only run if none of the present constraints expect their variables to be binary or integer during transformation */
   // conss = SCIPgetConss(scip);
   // nconss = SCIPgetNConss(scip);

   // /* create the variable mapping hash map */
   // SCIP_CALL( SCIPcreate(&relaxscip) );
   // SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(relaxscip), SCIPgetNVars(scip)) );
   // valid = FALSE;
   // SCIP_CALL( SCIPcopy(scip, relaxscip, varmap, consmap, "relaxscip", FALSE, FALSE, FALSE, FALSE, &valid) );
 
   // /**************************************************************************************************************/
   // /*First,                                                                                                      */
   // //*the probdata: where we get to identify the bad constraint we want to formulate(in our case, the slot conss) */
   // /***************************************************************************************************************/
   // int nvars = SCIPgetNVars(relaxscip);
   // SCIP_VAR** vars = SCIPgetVars(relaxscip);
   // SCIP_VAR** varbuffers;
   // int* badconss;

   // SCIPcreateprobdata(relaxscip,&probdata,SCIPgetConss(relaxscip),vars,&varbuffers,&badconss);     /*will be used to identify the # of slot(bad) constraints*/ 
   // int nSlotConss = SCIPgetNSlotConss(probdata);         //number of bad(slot) constraint
   // int allnconsvars = SCIPgetallnconsvars(probdata);    //sum of all nconsvars, used for creating later on an array to collect the list of varids in each row
   // int* listnconsvars = SCIPlistnconsvars(probdata);
   // int* listconsvarids = SCIPlistconsvarids(probdata);
   // int* increasingorder = SCIPlistincreasing(probdata);


   // /* we then create the vardata function for each variable, to see at which constraint the variable is found*/
   // FILE* TimeCollector;
   // TimeCollector = fopen("time.txt","w");
   // SCIP_CLOCK* varslottime;                 //to help us record the time
   // SCIP_CALL( SCIPcreateClock(relaxscip, &varslottime) );                     //* start time counting*  
   // SCIP_CALL(SCIPstartClock(relaxscip,varslottime)); 

   // SCIP_CLOCK* totaliteration;                 //to help us record the time
   // SCIP_CALL( SCIPcreateClock(relaxscip, &totaliteration) );                     //* start time counting*  



   // int* consids;

   // SCIP_Real* weights;
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&weights,nvars));   

   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&consids,nSlotConss));

   // SCIP_Real maxobj=0;
   // for (int v = 0; v < nvars; v++)
   // {
   //    SCIP_VAR* var = vars[v];
   //    weights[v]=SCIPvarGetObj(var);
   //    if(maxobj<weights[v]){maxobj=weights[v];}
   // }
   
   // for (int v = 0; v < nvars; v++)
   // { 
   //    int* varids;
   //    int NVarInBadConss=0;
   //    int nconsvars = 0;
   //    SCIP_VAR* var = vars[v];

   //    int varindex = SCIPvarGetIndex(var);                                    /* (2) */
   //    assert(varindex!= NULL);

   //    for (int r = 0; r < nSlotConss; ++r)
   //    {
   //       id = badconss[r];
   //       SCIP_CONS* cons = SCIPgetConss(relaxscip)[id];
   //       // printf("%s \t",SCIPconsGetName(cons));
   //       SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &valid)); 
   //       SCIP_CALL(SCIPgetConsVars(relaxscip, cons, varbuffers, nconsvars, &valid));
   //       if (!valid){abort(); }

   //       for (int j = 0; j < nconsvars; ++j)                                            /* (8) */
   //       {
   //          SCIP_VAR* varx = varbuffers[j];
   //          int varbufindex = SCIPvarGetIndex(varx);
   //          assert(varbufindex != NULL);
   //          // printf("%s\t \t%d",SCIPvarGetName(varx),varbufindex);
            
            
   //          /** if var[i] is in cons[c], write conspointer in VarConss and increase nVarConsscounter */
   //          if (varindex == varbufindex)                                           /* (9) */
   //          {
               
   //             // VarSlotConss[NVarInBadConss] = cons;
   //             consids[NVarInBadConss]=id;
   //             NVarInBadConss++;
   //             // printf(" %s \t,",SCIPconsGetName(cons));
   //          }
   //       }
   //    }

   //    SCIP_CALL(SCIPallocBufferArray(relaxscip, &varids, NVarInBadConss));
   //    for(int t=0;t<NVarInBadConss;t++)
   //    {
   //       varids[t]=consids[t];
   //       // printf("%d \t",varids[t]);
   //    }
   //    // printf("\n");
   // //    // vardata=SCIPvarGetData(var);
   //    SCIP_CALL(SCIPallocBlockMemory(scip , &vardata));     
   //    SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(vardata->varids), varids, NVarInBadConss));
   //    vardata->NVarInBadConss = NVarInBadConss;  /**copy nVarConss to VarData */
   //    vardata->varids = varids;
   //    // /**set the variable data to the variable*/
   //    SCIPvarSetData(var,vardata);  
   // }

   // SCIP_CALL(SCIPstopClock(relaxscip,varslottime));
   

   // FILE* AfterPreProcessing;
   // AfterPreProcessing = fopen("AfterPreProcessing.txt","w+");

   // // SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));

   // SCIPinfoMessage(relaxscip, TimeCollector, "\n row and column identified in (sec) : %f\n", SCIPgetClockTime(relaxscip, varslottime));
   // for(int r=0;r<nSlotConss;r++)
   // {
   //    id = badconss[r];
   //    SCIP_CONS* cons = SCIPgetConss(relaxscip)[id];
   //    SCIP_CALL(SCIPdelCons(relaxscip,cons));
   // }

   // /******************************************************************************************************************/
   // /*Next, we will do the initial iteration of finding the dual mulpliers of each slot conss, and their sum(dualsum) */
   // /* In the end, we will subtract this sum from the objective of the function.                                      */
   // /* It's initial, because while we would search for more dual multipliers to solve the Lagrangian relaxation       */
   // /******************************************************************************************************************/
   // SCIP_Real* dualmultipliers;
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&dualmultipliers,nSlotConss));
   
   // SCIP_Real* subgradients;
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&subgradients,nSlotConss));
   // //initialize subgradients;
   // SCIP_Real stepsize = 15;
   // SCIP_Real sumofduals=0;
   // for ( int r = 0; r < nSlotConss; ++r)
   // {
   //    dualmultipliers[r] = 0;
   //    sumofduals+=dualmultipliers[r];                    //adds the negative of the minimum in each iteration
   // }



   // // /*******************************************************************************************************/
   // // /* The reformulation of the problem can be written as follows                                          */
   // // //*>>>>>>>>>>>>>>>>>> min sum { (w[i]+sum{dual[j]})}x[i]-sum{dual[r]} <<<<<<<<<<<<                     */
   // // /*where i is nvars, j is NVarInBadConss, and r is nSlotConss for our case *******************************/
   // // /****************************************************************************************************************/
   // // /* The following function will add the following to the obj(weight) of the variable,                            */
   // // //*  the obj(weight) of var + the sum of the dualmultipliers of bad constraints which contains this variable    */
   // // /****************************************************************************************************************/
   
 
   // FILE* solutions;
   // solutions = fopen("sol.txt","wr");
   // FILE* dual;
   // dual= fopen("dual.txt","wr");
   // FILE* variableinfo; 
   // variableinfo = fopen("var.txt","wr");
   // FILE* subgrad;
   // subgrad = fopen("subgrads.txt","wr");
   // FILE* varobjects;
   // varobjects=fopen("varobjs.txt","wr");
   // FILE* lower;
   // lower=fopen("lowerbounds.txt","wr");
   // FILE* iter;
   // iter=fopen("iter.txt","wr");


   // //fprintf(lower, "hi");
   // SCIP_Real* solvals;  
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&solvals,nvars+2)); 
   // solvals[nvars+1]=0;  //for last solutions
   // solvals[nvars]=0; //for best solution

   // int maxiter=2;

   // int oscilatecounter=0;
   // int improvementcounter = 0;
   // SCIP_Real oscilator1=0;
   // SCIP_Real oscilator2=0;
   // SCIP_Real forcompare = -1000000000000000000;
   // SCIP_CALL(SCIPstartClock(relaxscip,totaliteration)); 

   // SCIP_Real* feasol;
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&feasol,nvars));               //will containt a feasible solution for our problem.
   // for(int v=0;v<nvars;v++)
   // {
   //    feasol[v]=-1;  //we assign initial values equal to -1, signifying that the variable's value hasn't been decided yet.
   // }

   // // for(int v=0;v<nvars;v++)
   // // {
   //    // printf(" %d ",feasol[v]);

   // // }

   

   // int* nvarsingoodconss;
   // SCIP_CALL(SCIPallocBufferArray(relaxscip,&nvarsingoodconss,SCIPgetNConss(relaxscip)));      //will contain {9,9,9,9,9,9} for the 6f4s problem.

   // int maxnvarsingoodconss = 0; //max number of variables found in a start constraint
   // int nconsvars = 0;            //number of vars in a startconss.

   // for(int r = 0; r<SCIPgetNConss(relaxscip);r++)
   // {
   //    SCIP_CONS* cons = SCIPgetConss(relaxscip)[r];    
   //    SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &valid)); 
   //    if(nconsvars>maxnvarsingoodconss){maxnvarsingoodconss=nconsvars;}
   //    nvarsingoodconss[r]=nconsvars;
   // }

   // // printf("%d \n",maxnvarsingoodconss);
   
   // SCIP_VAR** VARSinsidegoodconss;             //will contain the variable in a start constraint
   // SCIP_CALL(SCIPallocBufferArray(relaxscip, &VARSinsidegoodconss, maxnvarsingoodconss));          //the size is the max num a start constraint can hold. We do this not to allocate memory over and over again. 

   // for(int r = 0; r<SCIPgetNConss(relaxscip);r++)
   // {
   //    SCIP_CONS* cons = SCIPgetConss(relaxscip)[r];    
   //    SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &valid));
   //    SCIP_CALL(SCIPgetConsVars(relaxscip, cons, VARSinsidegoodconss, nconsvars, &valid));
   //    if (!valid){abort(); }
   //    // printf("\n %s\n",SCIPconsGetName(cons));
   //    for (int j = 0; j < nconsvars; ++j)                                            /* (8) */
   //    {
   //       SCIP_VAR* varx = (VARSinsidegoodconss)[j];
   //       // printf("%s\t",SCIPvarGetName(varx));
   //       int varbufindex = SCIPvarGetIndex(varx);  //get the index, which will be used in assigning values to the feassol.
   //       assert(varbufindex != NULL);
   //       printf("%d\t",varbufindex);

         

   //       if (feasol[varbufindex]==-1)
   //       {
   //          feasol[varbufindex]=1;
   //          for(int s=j+1; s<nconsvars;++s)
   //          {
   //             SCIP_VAR* varnext = (VARSinsidegoodconss)[s];
   //             int varnextindex = SCIPvarGetIndex(varnext);
   //             feasol[varnextindex]=0;
   //          }

   //          vardata=SCIPvarGetData(varx);
   //          int* varids = SCIPvardataGetvarids(vardata); 
   //          assert(varids=!NULL);
   //          int NVarInBadConss = SCIPvardataGetNVarInBadConss(vardata);
   //          printf("nvarincons = %d\t",NVarInBadConss);
            
   //          for(int t=0;t<NVarInBadConss;t++)
   //          {
   //             // printf("%d \t",varids[t]);
   //             // varids[t] gives the constraint address. There we still would like to find out which variables are found.
   //             for(int p=increasingorder[varids[t]]-listnconsvars[varids[t]]; p<increasingorder[varids[t]]; ++p)
   //             {

   //                if(SCIPvarGetIndex(vars[listconsvarids[p]])!=varbufindex)
   //                {
   //                   printf("var = %s\t",SCIPvarGetName(vars[listconsvarids[p]]));
   //                   if(feasol[listconsvarids[p]]==-1)
   //                   {
   //                      feasol[listconsvarids[p]]=0;
   //                   }
   //                }
   //             }
   //          }
   //          printf("\n");
   //       }

               
   //       printf("(%s,%d,%d)\n",SCIPvarGetName(varx), varbufindex,feasol[varbufindex]);


         

   //    }
   //    printf("\n");
   // }

   
   // SCIP_Real upperbound=0;
   // for(int v=0;v<nvars;v++)
   // {
   //    fprintf(solutions," (%s %f weight %f) \n ", SCIPvarGetName(vars[v]),feasol[v], weights[v]);
   //    upperbound+=(feasol[v]*SCIPvarGetObj(vars[v]));
   //    SCIP_CALL( SCIPsetRelaxSolVal(scip, relax, SCIPgetVars(scip)[i], feasol[v]) );
   // }
   // printf("upper bound  = %f\n", upperbound);
   // SCIP_CALL( SCIPmarkRelaxSolValid(scip, relax, TRUE) );

   











   // for(int iter=1;iter<=maxiter;iter++)
   // {
      
   //    for(int v=0;v<nvars;v++)
   //    {
   //       SCIP_VAR* var = vars[v];
   //       double sum =0;
         
   //       vardata=SCIPvarGetData(var);
   //       int* varids = SCIPvardataGetvarids(vardata); 
   //       assert(varids=!NULL);
   //       int NVarInBadConss = SCIPvardataGetNVarInBadConss(vardata);
   //       // if(NVarInBadConss==0){SCIPsetSolVal(relaxscip,) break;}
   //       // else
   //       // {
   //       // SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));
   //       // fprintf(varobjects,"%s \n",SCIPvarGetName(var));
   //       for(int t=0;t<NVarInBadConss;t++)
   //       {
   //          sum += dualmultipliers[varids[t]];
   //          // fprintf(varobjects,"{id = %d, dual = %f, sum = %f\t",varids[t], dualmultipliers[varids[t]],sum);
   //       }
   //       // fprintf(varobjects,"}\n\n");
   //       SCIP_CALL(SCIPaddVarObj(relaxscip,var,sum));

   //       // }
         
         
   //    }

   //    SCIPinfoMessage(relaxscip, TimeCollector, "\n finished changing the variable's weight after (sec) : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
      
   //    SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,-1*sumofduals));
   //    //SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));
   //    SCIPsetMessagehdlrQuiet(relaxscip, TRUE);
   //    // fclose(AfterPreProcessing);

   //    SCIP_CALL( SCIPtransformProb(relaxscip) );
   //    SCIP_CALL( SCIPsolve(relaxscip) );
   //    relaxval = SCIPgetPrimalbound(relaxscip);
   //    //printf("\ndualbound %f \n",SCIPgetDualbound(relaxscip));
   //    fprintf(lower,"%f\n",SCIPgetPrimalbound(relaxscip));
   //    SCIPdebugMessage("relaxation bound = %e status = %d\n", relaxval, SCIPgetStatus(relaxscip));

   //    /*store the highest lower bound*/      
   //    if(solvals[nvars]<SCIPgetPrimalbound(relaxscip)){solvals[nvars]=SCIPgetPrimalbound(relaxscip);}
   //    fprintf(variableinfo,"%f\n",solvals[nvars]);

      

   //    /*make sure we're not oscilating by adding a counter, which checks the absolute value between the difference of the previous few steps and make sure it's not the same. */
   //    oscilator2=abs(solvals[nvars+1]-SCIPgetPrimalbound(relaxscip));
   //    if(oscilator1==oscilator2){oscilatecounter++;}
   //    else{oscilator1=oscilator2; oscilatecounter==0;}
   //    //if(oscilatecounter==5){printf("repetition"); break;}
   //    //printf("dprev.sol=%f, current=%f, difference %f, coutner=%d, ",solvals[nvars+1],SCIPgetPrimalbound(relaxscip), oscilator2, oscilatecounter);
      
   //    /*store the solution on the last entry of solvals, so we can compare it in the next round for repetitions*/
   //    solvals[nvars+1]=SCIPgetPrimalbound(relaxscip);

   //    /*breaking criteria for iterations*/
   //    if(solvals[nvars]>forcompare){forcompare=solvals[nvars]; improvementcounter=0;}
   //    else{improvementcounter++;}
   //    //if(improvementcounter==10){break; fprintf(variableinfo,"%d\n",iter);}
   //    printf("terminator %d",improvementcounter);

   //    /*get the best solution*/   
   //    SCIP_SOL* bestsol = SCIPgetBestSol(relaxscip) ;
   //    SCIP_SOL** sols = SCIPgetSols(relaxscip);
   //    int nsols = SCIPgetNSols(relaxscip);
      
   //    //fprintf(lower,"%d iteration \n",iter);
   //    for(int n=0; n<nsols; n++)
   //    {
   //       //SCIP_CALL(SCIPprintSol(relaxscip,sols[n],lower,FALSE));
   //    }
      

   //    /*text output*/
   //    //SCIPinfoMessage(relaxscip, TimeCollector, "\n first iteration: problem solved after (sec) : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
   //    fprintf(solutions,"number of solutions %d, first iteration \t bound=%f, \t objsol=%f \n",nsols, SCIPgetPrimalbound(relaxscip),relaxval);
   //    // SCIP_CALL(SCIPprintBestSol(relaxscip,solutions,FALSE));

   //    /*store the solution in solvals so we can later export it to subgradient function*/
   //    SCIP_Real lowerbound=0;
   //    SCIPgetSolVals(relaxscip,bestsol,nvars,vars,solvals);
   //    //SCIP_CALL(SCIPprintSol(relaxscip,bestsol,dual,FALSE));

   //    SCIP_Real compare=0;
   //    for (int v = 0; v<nvars; ++v)
   //    {
   //       compare += solvals[v]*weights[v]; 
   //    }



   //    //stepsize = (stepsize+iter)/double(iter+1); 
   //    // fprintf(solutions, "\niteration %d\n",iter);
   //    // fprintf(dual, "\niteration %d\n",iter);
   //    // fprintf(variableinfo, "\niteration %d\n",iter);
   //    // fprintf(varobjects, "\niteration %d\n",iter);

   //    SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,sumofduals));
   //    // SCIP_CALL( SCIPfreeTransform(relaxscip) );
   //    // SCIP_CALL( SCIPtransformProb(relaxscip) );

   //    counter = 0;
   //    int checker = 0;
   //    for(int r=0; r<nSlotConss;++r)
   //    {
   //       id = badconss[r];
   //       double ax=-1;
   //       for(int s=counter;s<(counter+listnconsvars[r]);++s)
   //       {
   //          // printf("%s->",SCIPvarGetName(vars[listconsvarids[s]]));
   //          ax+=SCIPgetSolVal(relaxscip,bestsol,vars[listconsvarids[s]]);
   //          // fprintf(subgrad,"%s\t,%f\t, sum %f",SCIPvarGetName(vars[listconsvarids[s]]),SCIPgetSolVal(relaxscip,bestsol,vars[listconsvarids[s]]),ax);
            
   //       }
         
   //       counter += listnconsvars[r];
   //       if(ax>0){checker++;}
   //       subgradients[r]=ax;
   //       // fprintf(subgrad, "\n subgrad = %f \t",subgradients[r]);
         
   //    }
   //    /*breaking condition on finding a feasible solution*/
   //    if(checker==0){printf("#*#*#*result found\n"); break;}

   //    SCIP_CALL( SCIPfreeTransform(relaxscip) );
   //    SCIP_CALL( SCIPtransformProb(relaxscip) );
   
      

      
   //    for (int v = 0; v<nvars; ++v)
   //    {
   //       SCIP_VAR* var = vars[v];
         
   //       SCIP_CALL(SCIPchgVarObj(relaxscip,var,weights[v]));       
         
   //       // fprintf(variableinfo,"(%s,%f,%f)->%f\n",SCIPvarGetName(var),solvals[v],SCIPvarGetObj(var), weights[v]);
   //       lowerbound += solvals[v]*weights[v]; 
   //    }
   //    // fprintf(dual,"dualbound = %f, lowerbound=%f, norm of subgrad %f\t",SCIPgetPrimalbound(relaxscip),lowerbound, getnorm(subgradients,nSlotConss));
   //    // fprintf(lower,"%f\n",lowerbound);

      
   //    // SCIP_Real difference = 1000-SCIPgetPrimalbound(relaxscip);
   //    // if(improvementcounter<5){stepsize = 0.25*(difference)/(getnorm(subgradients,nSlotConss,stepsize)*getnorm(subgradients,nSlotConss));}
   //    // else{stepsize = 0.1*(difference)/(getnorm(subgradients,nSlotConss)*getnorm(subgradients,nSlotConss));}
   //    //fprintf(dual,"dualbound = %f, lowerbound=%f, norm of subgrad %f\t = %f \n" ,SCIPgetPrimalbound(relaxscip),lowerbound, getnorm(subgradients,nSlotConss), stepsize);
   //   stepsize =1;
   //    SCIP_CALL( SCIPfreeTransform(relaxscip) );
   //    //fprintf(solutions, "lowerbound = %f \n ", lowerbound);
   //    //SCIPinfoMessage(relaxscip, TimeCollector, "\n subgradients found after (sec) : %f\n, lowerbound = %f \n", SCIPgetClockTime(relaxscip, varslottime),lowerbound);
      
   //    //add back the sum of the duals we subtracted from the main obj function

   //    int sum=0;
   //    sumofduals = 0;

   //    for(int r=0; r<nSlotConss;++r)
   //    { 
   //       dualmultipliers[r] += subgradients[r]*stepsize;
   //       if(dualmultipliers[r]<0){dualmultipliers[r]=0;}
         
   //       sumofduals+=dualmultipliers[r];
   //       //fprintf(dual," then dual = %f step size %f, subgradient %f \n",dualmultipliers[r], stepsize,subgradients[r]);
   //    }
   //    // sumofduals=sum;
   //    // fprintf(dual,"iteration %d, sumofduals=%f\n",iter, sumofduals);
   //    SCIPinfoMessage(relaxscip, TimeCollector, "%f\n", SCIPgetClockTime(relaxscip, totaliteration));
   //    // if(checker==0){printf("solution found in %d iterations\n",iter); break;}
   // }
   // SCIPfreeTransform(relaxscip);
   // fclose(variableinfo);
   // fclose(dual);
   // fclose(subgrad);
   // fclose(varobjects);
   // fclose(solutions);
   // fclose(lower);


   // /* free memory */
   // SCIPhashmapFree(&varmap);
   // SCIP_CALL( SCIPfree(&relaxscip) );

   

   return SCIP_OKAY;
}




/** deinitialization method of relaxator (called before transformed problem is freed) */
#if 0
static
SCIP_DECL_RELAXEXIT(relaxExitlagr)
{  /*lint --e{715}*/
   SCIPerrorMessage("method of lagr relaxator not implemented yet\n");
   SCIPABORT(); /*lint --e{527}*/

   return SCIP_OKAY;
}
#else
#define relaxExitlagr NULL
#endif


/** solving process initialization method of relaxator (called when branch and bound process is about to begin) */
#if 0
static
SCIP_DECL_RELAXINITSOL(relaxInitsollagr)
{  /*lint --e{715}*/
   SCIPerrorMessage("method of lagr relaxator not implemented yet\n");
   SCIPABORT(); /*lint --e{527}*/

   return SCIP_OKAY;
}
#else
#define relaxInitsollagr NULL
#endif


/** solving process deinitialization method of relaxator (called before branch and bound process data is freed) */
#if 0
static
SCIP_DECL_RELAXEXITSOL(relaxExitsollagr)
{  /*lint --e{715}*/
   printf("hellow\n");

   
   return SCIP_OKAY;

}
#else
#define relaxExitsollagr NULL
#endif


/** execution method of relaxator */
static
SCIP_DECL_RELAXEXEC(relaxExeclagr)
{  
   SCIP* relaxscip;
   SCIP_HASHMAP* varmap;
   SCIP_HASHMAP* consmap;
   SCIP_CONS** conss;
   SCIP_PROBDATA* probdata;
   SCIP_VARDATA* vardata;
   SCIP_RELAXDATA* relaxdata;
   SCIP_Real relaxval;
   SCIP_Bool valid;
   int nconss;
   int i;
   int counter;
   int id;

   /*initialize relaxdata*/
   SCIP_CALL( SCIPallocBlockMemory(scip, &relaxdata) );

   *lowerbound = -SCIPinfinity(scip);
   *result = SCIP_DIDNOTRUN;

   /* we can only run if none of the present constraints expect their variables to be binary or integer during transformation */
   conss = SCIPgetConss(scip);
   nconss = SCIPgetNConss(scip);

   /* create the variable mapping hash map */
   SCIP_CALL( SCIPcreate(&relaxscip) );
   SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(relaxscip), SCIPgetNVars(scip)) );
   valid = FALSE;
   SCIP_CALL( SCIPcopy(scip, relaxscip, varmap, consmap, "relaxscip", FALSE, FALSE, FALSE, FALSE, &valid) );
 
   /**************************************************************************************************************/
   /*First,                                                                                                      */
   //*the probdata: where we get to identify the bad constraint we want to formulate(in our case, the slot conss) */
   /***************************************************************************************************************/
   int nvars = SCIPgetNVars(relaxscip);
   SCIP_VAR** vars = SCIPgetVars(relaxscip);
   SCIP_VAR** varbuffers;
   int* badconss;

   SCIPcreateprobdata(relaxscip,&probdata,SCIPgetConss(relaxscip),vars,&varbuffers,&badconss);     /*will be used to identify the # of slot(bad) constraints*/ 
   int nSlotConss = SCIPgetNSlotConss(probdata);         //number of bad(slot) constraint
   int allnconsvars = SCIPgetallnconsvars(probdata);    //sum of all nconsvars, used for creating later on an array to collect the list of varids in each row
   int* listnconsvars = SCIPlistnconsvars(probdata);
   int* listconsvarids = SCIPlistconsvarids(probdata);
   int* increasingorder = SCIPlistincreasing(probdata);


   /* we then create the vardata function for each variable, to see at which constraint the variable is found*/
   FILE* TimeCollector;
   TimeCollector = fopen("time.txt","w");
   FILE* solutions;
   solutions = fopen("sol.txt","wr");
   FILE* dual;
   dual= fopen("dual.txt","wr");
   FILE* variableinfo; 
   variableinfo = fopen("var.txt","wr");
   FILE* subgrad;
   subgrad = fopen("subgrads.txt","wr");
   FILE* varobjects;
   varobjects=fopen("varobjs.txt","wr");
   FILE* lower;
   lower=fopen("lowerbounds.txt","wr");
   FILE* iter;
   iter=fopen("iter.txt","wr");
   FILE* fromprob;
   fromprob=fopen("fromprobdata.txt","wr");


   SCIP_CLOCK* varslottime;                 //to help us record the time
   SCIP_CALL( SCIPcreateClock(relaxscip, &varslottime) );                     //* start time counting*  
   SCIP_CALL(SCIPstartClock(relaxscip,varslottime)); 

   SCIP_CLOCK* totaliteration;                 //to help us record the time
   SCIP_CALL( SCIPcreateClock(relaxscip, &totaliteration) );                     //* start time counting*  



   int* consids;

   SCIP_Real* weights;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&weights,nvars)); 


   SCIP_CALL(SCIPallocBufferArray(relaxscip,&consids,nSlotConss));

   SCIP_Real maxobj=0;
   for (int v = 0; v < nvars; v++)
   {
      SCIP_VAR* var = SCIPgetVars(scip)[v];
      weights[v]=SCIPvarGetObj(var);
      if(maxobj<weights[v]){maxobj=weights[v];}
   }
   
   for (int v = 0; v < nvars; v++)
   { 
      int* varids;
      int NVarInBadConss=0;
      int nconsvars = 0;
      SCIP_VAR* var = vars[v];

      int varindex = SCIPvarGetIndex(var);                                    /* (2) */
      
      assert(varindex!= NULL);

      for (int r = 0; r < nSlotConss; ++r)
      {
         id = badconss[r];
         SCIP_CONS* cons = SCIPgetConss(relaxscip)[id];
         //fprintf(solutions,"%s,%d \n",SCIPconsGetName(cons),r);
         SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &valid)); 
         SCIP_CALL(SCIPgetConsVars(relaxscip, cons, varbuffers, nconsvars, &valid));
         if (!valid){abort(); }

         for (int j = 0; j < nconsvars; ++j)                                            /* (8) */
         {
            SCIP_VAR* varx = varbuffers[j];
            int varbufindex = SCIPvarGetIndex(varx);
            assert(varbufindex != NULL);
            // printf("%s\t \t%d",SCIPvarGetName(varx),varbufindex);
            
            
            /** if var[i] is in cons[c], write conspointer in VarConss and increase nVarConsscounter */
            if (varindex == varbufindex)                                           /* (9) */
            {
               
               // VarSlotConss[NVarInBadConss] = cons;
               consids[NVarInBadConss]=r;
               NVarInBadConss++;
               // printf(" %s \t,",SCIPconsGetName(cons));
            }
         }
      }

      SCIP_CALL(SCIPallocBufferArray(relaxscip, &varids, NVarInBadConss));
      for(int t=0;t<NVarInBadConss;t++)
      {
         varids[t]=consids[t];
         // printf("%d \t",varids[t]);
      }
      // printf("\n");
   //    // vardata=SCIPvarGetData(var);
      SCIP_CALL(SCIPallocBlockMemory(scip , &vardata));     
      SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(vardata->varids), varids, NVarInBadConss));
      vardata->NVarInBadConss = NVarInBadConss;  /**copy nVarConss to VarData */
      vardata->varids = varids;
      vardata->varindex = varindex;
      // /**set the variable data to the variable*/
      SCIPvarSetData(var,vardata);  
   }

   SCIP_CALL(SCIPstopClock(relaxscip,varslottime));
   

   FILE* AfterPreProcessing;
   AfterPreProcessing = fopen("AfterPreProcessing.txt","w+");

   SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));

   SCIPinfoMessage(relaxscip, TimeCollector, "\n row and column identified in (sec) : %f\n", SCIPgetClockTime(relaxscip, varslottime));
   for(int r=0;r<nSlotConss;r++)
   {
      id = badconss[r];
      SCIP_CONS* cons = SCIPgetConss(relaxscip)[id];
      SCIP_CALL(SCIPdelCons(relaxscip,cons));
   }

   /******************************************************************************************************************/
   /*Next, we will do the initial iteration of finding the dual mulpliers of each slot conss, and their sum(dualsum) */
   /* In the end, we will subtract this sum from the objective of the function.                                      */
   /* It's initial, because while we would search for more dual multipliers to solve the Lagrangian relaxation       */
   /******************************************************************************************************************/
   SCIP_Real* dualmultipliers;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&dualmultipliers,nSlotConss));
   
   SCIP_Real* subgradients;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&subgradients,nSlotConss));
   //initialize subgradients;
   SCIP_Real stepsize = 15;
   SCIP_Real sumofduals=0;
   for ( int r = 0; r < nSlotConss; ++r)
   {
      dualmultipliers[r] = 0;
      sumofduals+=dualmultipliers[r];                    //adds the negative of the minimum in each iteration
   }



   /*******************************************************************************************************/
   /* The reformulation of the problem can be written as follows                                          */
   //*>>>>>>>>>>>>>>>>>> min sum { (w[i]+sum{dual[j]})}x[i]-sum{dual[r]} <<<<<<<<<<<<                     */
   /*where i is nvars, j is NVarInBadConss, and r is nSlotConss for our case *******************************/
   /****************************************************************************************************************/
   /* The following function will add the following to the obj(weight) of the variable,                            */
   //*  the obj(weight) of var + the sum of the dualmultipliers of bad constraints which contains this variable    */
   /****************************************************************************************************************/
   
 



   //fprintf(lower, "hi");
   SCIP_Real* solvals;  
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&solvals,nvars+2)); 
   solvals[nvars+1]=0;  //for last solutions
   solvals[nvars]=0; //for best solution



   int oscilatecounter=0;
   int improvementcounter = 0;
   SCIP_Real oscilator1=0;
   SCIP_Real oscilator2=0;
   SCIP_Real forcompare = -1000000000000000000;
   SCIP_CALL(SCIPstartClock(relaxscip,totaliteration)); 

   SCIP_Real* feasol;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&feasol,nvars));               //will containt a feasible solution for our problem.
   for(int v=0;v<nvars;v++)
   {
      feasol[v]=-1;  //we assign initial values equal to -1, signifying that the variable's value hasn't been decided yet.
   }

   

   int* nvarsingoodconss;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&nvarsingoodconss,SCIPgetNConss(relaxscip)));      //will contain {9,9,9,9,9,9} for the 6f4s problem.

   int maxnvarsingoodconss = 0; //max number of variables found in a start constraint
   int nconsvars = 0;            //number of vars in a startconss.

   for(int r = 0; r<SCIPgetNConss(relaxscip);r++)
   {
      SCIP_CONS* cons = SCIPgetConss(relaxscip)[r];  
      if(SCIPconsGetLhs(relaxscip,cons,&valid)==1)
      {  
         SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &valid)); 
         if(nconsvars>maxnvarsingoodconss){maxnvarsingoodconss=nconsvars;}
         nvarsingoodconss[r]=nconsvars;
      }
   }
   // printf("%d \n",maxnvarsingoodconss);
   
   SCIP_VAR** VARSinsidegoodconss;             //will contain the variable in a start constraint
   SCIP_CALL(SCIPallocBufferArray(relaxscip, &VARSinsidegoodconss, maxnvarsingoodconss));          //the size is the max num a start constraint can hold. We do this not to allocate memory over and over again. 
   //initialize this allocation
   for(int v=0; v<maxnvarsingoodconss; v++)
   {
      VARSinsidegoodconss[v]=SCIPgetVars(relaxscip)[0];
   }

   //create a feasible solution
   // SCIPinfoMessage(relaxscip, varobjects, "\n start of the heur solution generation : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
   // SCIP_Real beginheur = SCIPgetClockTime(relaxscip, totaliteration);
   SCIPgetFeasUpperbound(relaxscip, nconsvars, &VARSinsidegoodconss, &feasol, &vardata, increasingorder, listnconsvars, listconsvarids,&fromprob);
   // SCIP_Real endheur = SCIPgetClockTime(relaxscip, totaliteration);
   // SCIPinfoMessage(relaxscip, varobjects, "\n end of the heur solution generation : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
   // fprintf(varobjects,"time it took:%f",endheur-beginheur);

   SCIP_Real upperbound=0;
   SCIP_SOL* mysol;
   SCIP_CALL(SCIPclearRelaxSolVals(scip,relax));

   /* create working solution */
   SCIP_CALL( SCIPcreateSol(scip, &relaxdata->sol, NULL) );

   for(int v=0;v<nvars;v++)
   {
      SCIP_VAR* var = SCIPgetVars(scip)[v];
      
      if(feasol[v]==-1){feasol[v]=1;}
      fprintf(solutions," (%s %f weight %f) \n ", SCIPvarGetName(vars[v]),feasol[v], weights[v]);
      SCIPsetSolVal(scip,relaxdata->sol,var,feasol[v]);
      upperbound+=(feasol[v]*SCIPvarGetObj(vars[v]));
      SCIP_CALL(SCIPsetRelaxSolVal(scip, relax, SCIPgetVars(scip)[i], feasol[v]) );  //setting the solutions found here for the main scip problem.
   }
   // SCIPsetSolVals(relaxscip,relaxdata->sol,nvars,vars,feasol);
   printf("upper bound  = %f\n", upperbound);
   SCIP_CALL(SCIPprintSol(scip,relaxdata->sol,varobjects,FALSE));
   fprintf(varobjects,"heyyyyyyyyyyyyyyyyyyyy\n");

   // SCIP_CALL( SCIPsetObjlimit(relaxscip, upperbound));
   // SCIP_CALL( SCIPsetObjlimit(subscip, cutoff) );

   SCIP_CALL( SCIPtranslateSubSol(scip, relaxscip, relaxdata->sol, NULL, SCIPgetVars(scip), &mysol) );
   SCIP_CALL( SCIPtrySol(scip,mysol,TRUE,TRUE,TRUE,TRUE,TRUE,&valid));
   SCIP_CALL( SCIPtrySolFree(scip, &mysol, FALSE, FALSE, TRUE, TRUE, TRUE, &valid) );

   if( valid )
   {
      printf("heuristic found a solutions in subproblem; solution %d feasible in original problem\n");
      SCIPdebugMsg(scip, "heuristic found a solutions in subproblem; solution %d feasible in original problem\n");
   }
   

   // SCIP_CALL(SCIPsetRelaxSolVals(scip, relax, nvars, SCIPgetVars(scip),feasol,FALSE));
  
   SCIP_CALL( SCIPmarkRelaxSolValid(scip, relax, TRUE) );
   *result = SCIP_SUCCESS;
   
   SCIP_Real change=0;//for saving the dual solution of previous. 
   int maxiter=2;
   int stopping = 0;

   SCIP_Real lowfixer = -SCIPinfinity(scip);//used for fixing the lowerbounds. 

   for(int iter=1;iter<=maxiter;iter++)
   {
      SCIP_Real* solgenerator;
      SCIP_CALL(SCIPallocBufferArray(relaxscip,&solgenerator,nvars));               //will containt a feasible solution for our problem.
      
      SCIP_SOL* generatedsol;

      for(int v=0;v<nvars;v++)
      {
         SCIP_VAR* var = vars[v];
         double sum =0;
         solgenerator[v]=-1;

         vardata=SCIPvarGetData(var);
         int* varids = SCIPvardataGetvarids(vardata); 
         assert(varids=!NULL);
         int NVarInBadConss = SCIPvardataGetNVarInBadConss(vardata);
         // if(NVarInBadConss==0){SCIPsetSolVal(relaxscip,) break;}
         // else
         // {
         // SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));
         // fprintf(varobjects,"%s \n",SCIPvarGetName(var));
         for(int t=0;t<NVarInBadConss;t++)
         {
            sum += dualmultipliers[varids[t]];
            // fprintf(varobjects,"{id = %d, dual = %f, sum = %f\t",varids[t], dualmultipliers[varids[t]],sum);
         }
         // fprintf(varobjects,"}\n\n");
         SCIP_CALL(SCIPaddVarObj(relaxscip,var,sum));

         // }
         
         
      }

   //    SCIPinfoMessage(relaxscip, TimeCollector, "\n finished changing the variable's weight after (sec) : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
      
      SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,-1*sumofduals));
      //SCIP_CALL(SCIPprintOrigProblem(relaxscip, AfterPreProcessing, "lp", FALSE));
      SCIPsetMessagehdlrQuiet(relaxscip, TRUE);
      // fclose(AfterPreProcessing);

      SCIP_CALL( SCIPtransformProb(relaxscip) );
      SCIP_CALL( SCIPsolve(relaxscip) );
      // relaxval = SCIPgetPrimalbound(relaxscip);
      //printf("\ndualbound %f \n",SCIPgetDualbound(relaxscip));
      fprintf(lower,"%f\t",SCIPgetPrimalbound(relaxscip));
      printf("relaxation bound = %e status = %d\n", relaxval, SCIPgetStatus(relaxscip));

      /*store the highest lower bound*/      
      if(solvals[nvars]<SCIPgetPrimalbound(relaxscip)){solvals[nvars]=SCIPgetPrimalbound(relaxscip);}
      

      

      /*make sure we're not oscilating by adding a counter, which checks the absolute value between the difference of the previous few steps and make sure it's not the same. */
      oscilator2=abs(solvals[nvars+1]-SCIPgetPrimalbound(relaxscip));
      if(oscilator1==oscilator2){oscilatecounter++;}
      else{oscilator1=oscilator2; oscilatecounter==0;}
      //if(oscilatecounter==5){printf("repetition"); break;}
      //printf("dprev.sol=%f, current=%f, difference %f, coutner=%d, ",solvals[nvars+1],SCIPgetPrimalbound(relaxscip), oscilator2, oscilatecounter);
      
      /*store the solution on the last entry of solvals, so we can compare it in the next round for repetitions*/
      solvals[nvars+1]=SCIPgetPrimalbound(relaxscip);

      /*breaking criteria for iterations*/
      if(solvals[nvars]>forcompare){forcompare=solvals[nvars]; improvementcounter=0;}
      else{improvementcounter++;}
      //if(improvementcounter==10){break; fprintf(variableinfo,"%d\n",iter);}
      printf("terminator %d",improvementcounter);
      if(improvementcounter==50){break;}

      /*get the best solution*/   
      SCIP_SOL* bestsol = SCIPgetBestSol(relaxscip) ;
      SCIP_SOL** sols = SCIPgetSols(relaxscip);
      int nsols = SCIPgetNSols(relaxscip);
      
      //fprintf(lower,"%d iteration \n",iter);
      for(int n=0; n<nsols; n++)
      {
         SCIP_CALL(SCIPprintSol(relaxscip,sols[n],varobjects,FALSE));   
      }
      fprintf(varobjects,"Hey hey hey \n");

      /*text output*/
      //SCIPinfoMessage(relaxscip, TimeCollector, "\n first iteration: problem solved after (sec) : %f\n", SCIPgetClockTime(relaxscip, totaliteration));
      //fprintf(solutions,"number of solutions %d, first iteration \t bound=%f, \t objsol=%f \n",nsols, SCIPgetPrimalbound(relaxscip),relaxval);
      // SCIP_CALL(SCIPprintBestSol(relaxscip,solutions,FALSE));

      /*store the solution in solvals so we can later export it to subgradient function*/
      SCIPgetSolVals(relaxscip,bestsol,nvars,SCIPgetVars(relaxscip),solvals);
      //SCIP_CALL(SCIPprintSol(relaxscip,bestsol,dual,FALSE));


      for(int v=0;v<nvars;v++)
      {
         if(SCIPgetSolVal(relaxscip,bestsol,SCIPgetVars(relaxscip)[v])==1){solgenerator[v]=2;}
         else{solgenerator[v]==-1;}
      }
      // printf("what's going on\n");

      SCIPgetFeasUpperbound(relaxscip, nconsvars, &VARSinsidegoodconss, &solgenerator, &vardata, increasingorder, listnconsvars, listconsvarids,&subgrad);
      
      SCIP_Real compare=0;

      for(int v=0;v<nvars;v++)
      {
         if(solgenerator[v]==2){solgenerator[v]=1;}
         SCIP_VAR* var = SCIPgetVars(scip)[v];
         fprintf(solutions," (%s %f weight %f) \n ", SCIPvarGetName(vars[v]),solgenerator[v], weights[v]);
         
         // printf("%s,%f,\n",solgenerator[v], SCIPvarGetName(vars[v]));
         // SCIPsetSolVal(scip,relaxdata->sol,var,feasol[v]);
         compare+=solgenerator[v]*weights[v];
         // SCIP_CALL(SCIPsetRelaxSolVal(scip, relax, SCIPgetVars(scip)[i], feasol[v]) );  //setting the solutions found here for the main scip problem.
      }
      // fprintf(subgrad,"upper bound  = %f\n", compare);
      // fprintf(solutions, "nextround");
      // SCIP_CALL(SCIPprintSol(scip,relaxdata->sol,varobjects,FALSE));
      // fprintf(varobjects,"heyyyyyyyyyyyyyyyyyyyy\n");
      
      if((*lowerbound)<SCIPgetLowerbound(relaxscip))
      {
         *lowerbound = SCIPgetLowerbound(relaxscip);

         printf("lower bound %f %f \n",*lowerbound,SCIPgetLowerbound(relaxscip));
      }
      
      if(compare>upperbound){upperbound = compare;}
      // SCIP_CALL( SCIPsetObjlimit(relaxscip, upperbound) );


      SCIP_CALL( SCIPtranslateSubSol(scip, relaxscip, relaxdata->sol, NULL, SCIPgetVars(scip), &generatedsol) );
      SCIP_CALL( SCIPtrySol(scip,generatedsol,FALSE, FALSE, TRUE, TRUE, TRUE,&valid));
      // SCIP_CALL( SCIPtrySolFree(scip, &generatedsol, FALSE, FALSE, TRUE, TRUE, TRUE, &valid) );

      for(int v=0;v<nvars;v++)
      {
        
         SCIP_VAR* var = SCIPgetVars(scip)[v];
         printf("%s,%f,\n", SCIPvarGetName(vars[v]), SCIPgetSolVal(scip,generatedsol,var));


      }
      if( valid )
      {
         printf("KKKKK");
         printf("heuristic found a solutions in subproblem; solution %d feasible in original problem\n");
         SCIPdebugMsg(scip, "heuristic found a solutions in subproblem; solution %d feasible in original problem\n");
      }
      else{
         printf("KKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKK");
      }


      //stepsize = (stepsize+iter)/double(iter+1); 
      // fprintf(solutions, "\niteration %d\n",iter);
      // fprintf(dual, "\niteration %d\n",iter);
      // fprintf(variableinfo, "\niteration %d\n",iter);
      // fprintf(varobjects, "\niteration %d\n",iter);

      SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,sumofduals));
      // SCIP_CALL( SCIPfreeTransform(relaxscip) );
      // SCIP_CALL( SCIPtransformProb(relaxscip) );

      counter = 0;
      int checker = 0;
      for(int r=0; r<nSlotConss;++r)
      {
         id = badconss[r];
         double ax=-1;
         for(int s=counter;s<(counter+listnconsvars[r]);++s)
         {
            // printf("%s->",SCIPvarGetName(vars[listconsvarids[s]]));
            ax+=SCIPgetSolVal(relaxscip,bestsol,vars[listconsvarids[s]]);
            // fprintf(subgrad,"%s\t,%f\t, sum %f",SCIPvarGetName(vars[listconsvarids[s]]),SCIPgetSolVal(relaxscip,bestsol,vars[listconsvarids[s]]),ax);
            
         }
         
         counter += listnconsvars[r];
         if(ax>0){checker++;}
         subgradients[r]=ax;
         // fprintf(subgrad, "\n subgrad = %f \t",subgradients[r]);
         
      }
      /*breaking condition on finding a feasible solution*/
      if(checker==0){printf("#*#*#*result found\n"); break;}

      SCIP_CALL( SCIPfreeTransform(relaxscip) );
      SCIP_CALL( SCIPtransformProb(relaxscip) );
   
      

      
      for (int v = 0; v<nvars; ++v)
      {
         SCIP_VAR* var = vars[v];
         
         SCIP_CALL(SCIPchgVarObj(relaxscip,var,weights[v]));       
         
         // fprintf(variableinfo,"(%s,%f,%f)->%f\n",SCIPvarGetName(var),solvals[v],SCIPvarGetObj(var), weights[v]);
         *lowerbound += solvals[v]*weights[v]; 
      }
      fprintf(dual,"dualbound = %f, lowerbound=%f, norm of subgrad %f\t",SCIPgetPrimalbound(relaxscip),&lowerbound, getnorm(subgradients,nSlotConss));
      fprintf(lower,"\t %f",&lowerbound);


      
      SCIP_Real difference = 1500000-SCIPgetPrimalbound(relaxscip);
      SCIP_Real progress = SCIPgetPrimalbound(relaxscip)-change;
      printf("\t %f\n",progress);

      // if(difference>1)
      // {
      //    if(improvementcounter<5){stepsize = -2*(difference)/(getnorm(subgradients,nSlotConss)*getnorm(subgradients,nSlotConss));}
      //    else{stepsize =-1*(difference)/(getnorm(subgradients,nSlotConss)*getnorm(subgradients,nSlotConss));}
      // }
      // else{stepsize=1;}
      if(progress<0.1){stepsize=stepsize/iter; stopping++;}
      stepsize = 244.98198985280004;

      // if(iter<2*int(maxiter/3)){stepsize = 55;}
      // else if(2*int(maxiter/3)<=iter<=4*int(maxiter/5)){stepsize=75;}
      // else{stepsize=40;}
      // if(stopping==maxiter/4){ break;}
      fprintf(dual,"dualbound = %f, lowerbound=%f, norm of subgrad %f\t stepsize= %f \n" ,SCIPgetPrimalbound(relaxscip),&lowerbound, getnorm(subgradients,nSlotConss), stepsize);
      change = SCIPgetPrimalbound(relaxscip);
      fprintf(variableinfo,"%f\n",solvals[nvars]);
      fprintf(lower,"\t norm=%f\n",getnorm(subgradients,nSlotConss));
      SCIP_CALL( SCIPfreeTransform(relaxscip) );
      // fprintf(solutions, "lowerbound = %f \n ", lowerbound);
      //SCIPinfoMessage(relaxscip, TimeCollector, "\n subgradients found after (sec) : %f\n, &lowerbound = %f \n", SCIPgetClockTime(relaxscip, varslottime),&lowerbound);
      
      //add back the sum of the duals we subtracted from the main obj function

      int sum=0;
      sumofduals = 0;

      for(int r=0; r<nSlotConss;++r)
      { 
         dualmultipliers[r] += subgradients[r]*stepsize;
         if(dualmultipliers[r]<0){dualmultipliers[r]=0;}
         
         sumofduals+=dualmultipliers[r];
         //fprintf(dual," then dual = %f step size %f, subgradient %f \n",dualmultipliers[r], stepsize,subgradients[r]);
      }
      // sumofduals=sum;
      // fprintf(dual,"iteration %d, sumofduals=%f\n",iter, sumofduals);
      SCIPinfoMessage(relaxscip, TimeCollector, "%f\n", SCIPgetClockTime(relaxscip, totaliteration));
      // if(checker==0){printf("solution found in %d iterations\n",iter); break;}
      // SCIP_CALL( SCIPtrySolFree(scip, &generatedsol, FALSE, FALSE, TRUE, TRUE, TRUE, &valid) );
      mysol = generatedsol;
   }
   SCIPfreeTransform(relaxscip);
   fclose(variableinfo);
   fclose(dual);
   fclose(subgrad);
   fclose(varobjects);
   fclose(solutions);
   fclose(lower);
   fclose(fromprob);
   *lowerbound = solvals[nvars];
   *result = SCIP_SUCCESS;
   printf("\nis it solved %d\n",SCIPisRelaxSolValid(scip));
   relaxval = solvals[nvars];
   SCIPdebugMessage("relaxation bound = %e status = %d\n", relaxval, SCIPgetStatus(relaxscip));
   SCIP_CALL( SCIPmarkRelaxSolValid(scip, relax, TRUE) );
   
   if( SCIPgetStatus(relaxscip) == SCIP_STATUS_OPTIMAL )
   {
      /* store relaxation solution in original SCIP if it improves the best relaxation solution thus far */
      if( (! SCIPisRelaxSolValid(scip)) || SCIPisGT(scip, relaxval, SCIPgetRelaxSolObj(scip)) )
      {
         SCIPdebugMsg(scip, "Setting LP relaxation solution, which improved upon earlier solution\n");


         SCIP_CALL( SCIPclearRelaxSolVals(scip, relax) );

         for( i = 0; i < SCIPgetNVars(scip); ++i )
         {
            SCIP_VAR* relaxvar;
            SCIP_Real solval;

            relaxvar = (SCIP_VAR*)SCIPhashmapGetImage(varmap, SCIPgetVars(scip)[i]);
            assert(relaxvar != NULL);

            solval = SCIPgetSolVal(relaxscip, SCIPgetBestSol(relaxscip), relaxvar);

            SCIP_CALL( SCIPsetRelaxSolVal(scip, relax, SCIPgetVars(scip)[i], solval) );
         }

         /* mark relaxation solution to be valid and inform SCIP that the relaxation included all LP rows */
         SCIP_CALL( SCIPmarkRelaxSolValid(scip, relax, TRUE) );
   
      }
      SCIPdebugMsg(scip, "LP lower bound = %g\n", relaxval);

      *lowerbound = relaxval;
      *result = SCIP_SUCCESS;
   }
   else if( SCIPgetStatus(relaxscip) == SCIP_STATUS_INFEASIBLE )
   {
      SCIPdebugMsg(scip, "cutting off node\n");
      *result = SCIP_CUTOFF;
   }

   /* free memory */
   SCIPhashmapFree(&varmap);
   SCIP_CALL( SCIPfree(&relaxscip) );
   return SCIP_OKAY;
}






/*
 * relaxator specific interface methods
 */

/** creates the lagr relaxator and includes it in SCIP */
SCIP_RETCODE SCIPincludeRelaxlagrangian(
   SCIP*                 scip                /**< SCIP data structure */
   )
{
   SCIP_RELAXDATA* relaxdata;
   SCIP_RELAX* relax;

   /* create lagr relaxator data */
   SCIP_CALL(SCIPallocMemory(scip, &relaxdata));
   relaxdata = NULL;
   /* TODO: (optional) create relaxator specific data here */

   relax = NULL;

   /* include relaxator */

   SCIP_CALL( SCIPincludeRelaxBasic(scip, &relax, RELAX_NAME, RELAX_DESC, RELAX_PRIORITY, RELAX_FREQ,
         relaxExeclagr, relaxdata) );

   assert(relax != NULL);

   /* set non fundamental callbacks via setter functions */
   // SCIP_CALL( SCIPsetRelaxCopy(scip, relax, relaxCopylagr) );
   SCIP_CALL( SCIPsetRelaxFree(scip, relax, relaxFreelagr) );
   SCIP_CALL( SCIPsetRelaxInit(scip, relax, relaxInitlagr) );
   SCIP_CALL( SCIPsetRelaxExit(scip, relax, relaxExitlagr) );
   SCIP_CALL( SCIPsetRelaxInitsol(scip, relax, relaxInitsollagr) );
   SCIP_CALL( SCIPsetRelaxExitsol(scip, relax, relaxExitsollagr) );

   /* add lagr relaxator parameters */

   /* TODO: (optional) add relaxator specific parameters with SCIPaddTypeParam() here */

   return SCIP_OKAY;
}
