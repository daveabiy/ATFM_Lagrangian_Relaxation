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
   int                              nVarConss;
   int                              nbadconssVarisin;                 /**<number of slot constraints the variable is occuring in*/  
   SCIP_Real                        varquotient;
   int*                             consscontainingvar;
   int*                             varids;
   int                              varindex;
};

/*create the variable data, specifically the column of the bad constraint. i.e. non-zero entries of the relaxed constraint matrix. It also saves the var index with the variable.*/
static
SCIP_RETCODE SCIPcreateVarData(
   SCIP* scip,
   SCIP_VAR** vars,
   SCIP_VAR** varbuffers, 
   int nSlotConss,
   int* badconss,
   int* consids,
   SCIP_VARDATA* vardata,
   FILE* file
)
{
   SCIP_Bool valid;
   for (int v = 0; v < SCIPgetNVars(scip); v++)
   { 
      int id = 0;
      int* consscontainingvar;
      int nbadconssVarisin=0;                         //will contains in how many of the relaxed constraints, a variable is found. This can be thought of as the sum of the column matrix. 
      int nconsvars = 0;
      SCIP_VAR* var = SCIPgetVars(scip)[v];           //get the variable

      int varindex = SCIPvarGetIndex(var)-SCIPvarGetIndex(vars[0]);             //get the index
      assert(varindex!= NULL);

      for (int r = 0; r < nSlotConss; ++r)            //nSlotConss is the number of rows of the relaxed constraint. it's found in the SCIPcreateprobdata function.
      {
         id = badconss[r];                            // this id is created in the case of presolving, just in case the constraints have been rearranged. We would like to save the ids of the relaxed conss in badconss
         SCIP_CONS* cons = SCIPgetConss(scip)[id];  //This gets the relaxed constraint. 
         //fprintf(file,"%s,%d \n",SCIPconsGetName(cons),r);
         SCIP_CALL(SCIPgetConsNVars(scip, cons, &nconsvars, &valid));    //get the number of variables in that constraint and save it to nconsvars
         SCIP_CALL(SCIPgetConsVars(scip, cons, varbuffers, nconsvars, &valid));   //get the variables themselves in the varbuffer array. 
         if (!valid){abort(); }           //If the nconsvars=0, or if Varbuffers has not gotten those variables, about this iteration. 

         for (int j = 0; j < nconsvars; ++j)             //create a loop of nconsvars to get all the variables in the constraint. 
         {
            SCIP_VAR* varx = varbuffers[j];              //remember that varbuffers contains all the variables in the constraint. 
            int varbufindex = SCIPvarGetIndex(varx)-SCIPvarGetIndex(vars[0]);     //get the index of the variable
            assert(varbufindex != NULL);
            // fprintf(file, "%s\t \t%d",SCIPvarGetName(varx),varbufindex);
            
            
            /**this is the main part. We check if vars[i] is in cons[id], and then save that constrain in consids. Remember that consids has been created outside this function with a size of the nslotconss. Meaning it is capable of saving all ids. */
            if (varindex == varbufindex)                                           /* (9) */
            {
               consids[nbadconssVarisin]=r;
               nbadconssVarisin++;
               // fprintf(file, " %s \t,",SCIPconsGetName(cons));
            }
         }
      }

      SCIP_CALL(SCIPallocBufferArray(scip, &consscontainingvar, nbadconssVarisin));    /*for a better allocation of memory, we only create enough array to save the non-zero elements of the column. the size is nbadconssVarisin.*/
      for(int t=0;t<nbadconssVarisin;t++)
      {
         consscontainingvar[t]=consids[t];
         // fprintf(file, "%d \t",consscontainingvar[t]);
      }
      // fprintf(file,"\n");

      SCIP_CALL(SCIPallocBlockMemory(scip , &vardata));     
      SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(vardata->consscontainingvar), consscontainingvar, nbadconssVarisin));
      vardata->nbadconssVarisin = nbadconssVarisin;  /**saves the number of relaxeds constraints the variable was originally found it.*/
      vardata->consscontainingvar = consscontainingvar;  /**saves the relaxed constraints in which this variable is found in.*/
      vardata->varindex = varindex;                /**save the varindex, just for assurance, incase it changes. */
      /**set the variable data to the variable*/
      SCIPvarSetData(var,vardata);  
                  
   }
   return SCIP_OKAY;
}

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

int SCIPvardataGetnbadconssVarisin(
	SCIP_VARDATA* vardata     /**< variable data */
)
 {
    return vardata->nbadconssVarisin;
 }

int* SCIPvardataGetconsscontainingvar(
	SCIP_VARDATA* vardata     /**< variable data */
)
 {
    return vardata->consscontainingvar;
 }

int SCIPvardatagetVarindex(
   SCIP_VARDATA* vardata
){
   return vardata->varindex;
}


static
SCIP_DECL_RELAXINIT(relaxInitlagr)
{  /*lint --e{715}*/
   
   
  return SCIP_OKAY;
}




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

   SCIPerrorMessage("method of lagr relaxator not implemented yet\n");
   SCIPABORT(); /*lint --e{527}*/

   return SCIP_OKAY;
}
#else
#define relaxExitsollagr NULL
#endif


/** execution method of relaxator */
static
SCIP_DECL_RELAXEXEC(relaxExeclagr)
{  
   printf("hellow\n");
   SCIP* relaxscip;
   SCIP_HASHMAP* varmap;
   SCIP_HASHMAP* consmap;

   SCIP_PROBDATA* probdata;
   SCIP_VARDATA* vardata;
   SCIP_RELAXDATA* relaxdata;
   
   SCIP_Real relaxval;
   SCIP_Bool valid;

   // int i,r,t,s = 0;
   // int counter;
   // int id;

   /*initialize relaxdata*/
   SCIP_CALL( SCIPallocBlockMemory(scip, &relaxdata) );

   *lowerbound = 80;
   *result = SCIP_SUCCESS;
   relaxval = 0;

   /* we can only run if none of the present constraints expect their variables to be binary or integer during transformation */
   SCIP_CONS** conss = SCIPgetConss(scip);
   int nconss = SCIPgetNConss(scip);

   // /* create the variable mapping hash map */
   // SCIP_CALL( SCIPcreate(&relaxscip) );
   // SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(relaxscip), SCIPgetNVars(scip)));
   // valid = FALSE;
   // SCIP_CALL( SCIPcopy(scip, relaxscip, varmap, consmap, "relaxscip", FALSE, FALSE, FALSE, FALSE, &valid) );

   /**************************************************************************************************************/
   /*First,                                                                                                      */
   //*the probdata: where we get to identify the bad constraint we want to formulate(in our case, the slot conss) */
   /***************************************************************************************************************/
   SCIP_VAR** vars = SCIPgetVars(scip);
   SCIP_VAR** varbuffers;  //will be used for saving the variables contained in a single constraint. The size will be determined using scipgetnconsvars. 
   int* badconss;       //will be used for saving the rows that are to be relaxed.
   int* goodconss;      //will be used for saving the rows that will remain as a constraint.
   int nvars = SCIPgetNVars(scip);

   int* saveindexes; 
   SCIP_CALL(SCIPallocBufferArray(scip, &saveindexes, nvars));
   for(int v = 0; v < nvars; v++)
   {
      saveindexes[v]=SCIPvarGetIndex(vars[v])-SCIPvarGetIndex(vars[0]);
      // printf("(%s %d)\n", SCIPvarGetName(vars[v]),saveindexes[v]);
   }
   

   SCIPcreateprobdata(scip,&probdata,&varbuffers,&badconss,&goodconss,saveindexes);     /*will be used to identify the # of slot(bad) constraints*/ 
   int nSlotConss = SCIPgetNSlotConss(probdata);         // Number of bad constrains. To change this, only change the sign of the condition. eg. 36
   int allnconsvars = SCIPgetallnconsvars(probdata);    //sum of all nconsvars, used later for creating an array that collects the list of varids in each row. here all = 99
   int* listnconsvars = SCIPlistnconsvars(probdata);     // 2  2  2  2  2  2  2  2  2  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 
   int* listconsvarids = SCIPlistconsvarids(probdata);   //contains in order the list of varindexes found in each bad constraint: (non zero coloums in each row). Examples {0,10,1,11,2,12,...}
   int* increasingorder = SCIPlistincreasing(probdata);  // 2  4  6  8  10  12  14  16  18  21  24  27  30  33  36  39  42  45  48  51  54  57  60  63  66  69  72  75  78  81  84  87  90  93  96  99
   int* storenconsvars = SCIPprobdataGetStorenconsvars(probdata) ;                   //will store the nconsvars in good constraints in an increasing order, eg. 9 9 9 9 9 9 9 
   int* arrangedgoodconss = SCIPprobdataGetArrangedgoodconss(probdata);                // will store the arranged cons ids(row numbers) according to the nconsvars. eg, 37,38,39,40,41,42,43

   int* consids;
   SCIP_CALL(SCIPallocBufferArray(scip,&consids,nSlotConss));  //consids can be considered the array containing non-zero entries in each column. 

   FILE* varobjects;
   varobjects=fopen("varobjs.txt","wr");

   /**************************************************************************************************************/
   /*second, adding the vardata for each variable. This is the column information. The vardata contains informations like:*/
   /*   - Where in the relaxed constraint is this variable found. ex. for var1, row 0 and 10.                     */
   /*   - the index of each variable, just in case their original index was changed, and                          */
   /*   - how many rows in total this variable is fund in                                                         */
   /***************************************************************************************************************/
   SCIPcreateVarData(scip,vars,varbuffers,nSlotConss,badconss,consids,vardata,varobjects);


   /*Next, we create a feasible solution so we can find an upperbound*/
   int* feasol;
   SCIP_CALL(SCIPallocBufferArray(scip,&feasol,nvars));               //will containt a feasible solution for our problem.

   SCIP_Real* weights;
   SCIP_CALL(SCIPallocBufferArray(scip,&weights,nvars));              //will contain the delay(weight) of each variable in the original problem.
   for(int v=0;v<nvars;v++)
   {
      weights[v] = SCIPvarGetObj(vars[v]);
      feasol[v]=-1;  //we assign initial values equal to -1, signifying that the variable's value hasn't been decided yet.
   }
   FILE* feasolfile;
   feasolfile=fopen("feasol.txt","wr");

   SCIP_VAR** VARSinsidegoodconss;             //will contain the variable in a start constraint
   SCIP_CALL(SCIPallocBufferArray(scip, &VARSinsidegoodconss, storenconsvars[nconss-nSlotConss-1]));          //the size is the max num a start constraint can hold. We do this not to allocate memory over and over again. 

   //initialize this allocation
   for(int v=0; v<storenconsvars[nconss-nSlotConss-1]; v++)
   {
      VARSinsidegoodconss[v]=SCIPgetVars(scip)[0];
   }

   SCIP_SOL* mysol;
   SCIP_Real objval;
   SCIP_CALL(SCIPclearRelaxSolVals(scip,relax));
   SCIP_CALL( SCIPcreateSol(scip, &relaxdata->sol, NULL) );

   /* create working solution */
   SCIPgetFeasUpperbound(scip,&vardata, &VARSinsidegoodconss, &feasol, nSlotConss, increasingorder, listnconsvars, listconsvarids, arrangedgoodconss, &feasolfile, weights, &objval,&mysol);

   for(int v=0;v<nvars;v++)
   {
      
      feasol[v]=-1;  //we assign initial values equal to -1, signifying that the variable's value hasn't been decided yet.
      for(int j=0;j<8;j++) 
      {
         feasol[9*j+2]=2;
      }
   }

   SCIP_SOL* anothersol;
   SCIP_Real anotherobjval;
   SCIPgetFeasUpperbound(scip,&vardata, &VARSinsidegoodconss, &feasol, nSlotConss, increasingorder, listnconsvars, listconsvarids, arrangedgoodconss, &feasolfile, weights, &anotherobjval,&anothersol);


   fclose(feasolfile);   
   fclose(varobjects);

   // /* free memory */
   // SCIPhashmapFree(&varmap);
   // SCIP_CALL( SCIPfree(&relaxscip) );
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
   SCIP_CALL( SCIPsetRelaxInitsol(scip, relax, relaxInitsollagr) );
   SCIP_CALL( SCIPsetRelaxExitsol(scip, relax, relaxExitsollagr) );

   /* add lagr relaxator parameters */

   /* TODO: (optional) add relaxator specific parameters with SCIPaddTypeParam() here */

   return SCIP_OKAY;
}
