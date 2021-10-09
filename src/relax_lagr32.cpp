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
#include "scip/cons_countsols.c"

#include "probdata_lagr.h"
#include "vardata_lagr.h"




#define RELAX_NAME             "lagr"
#define RELAX_DESC             "relaxator template"
#define RELAX_PRIORITY         500
#define RELAX_FREQ             1




/*
 * Data structures
 */

/* TODO: fill in the necessary relaxator data */

/** relaxator data */
struct SCIP_RelaxData

{
   SCIP_SOL* sol;         /**current solution(working solution)*/
   SCIP_VARDATA* vardata;
   SCIP_Real* bestsolvals;
   SCIP_Real* feasiblesol;
   SCIP_Real* upperbound;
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

static
SCIP_DECL_RELAXINIT(relaxInitlagr)
{  /*lint --e{715}*/
   printf("hellow\n");

   using std::cout;
   SCIP*                                  relaxscip;                   //a copy of the scip we can work on
   SCIP_HASHMAP*                          varmap;                      //to map the variables from scip to relaxscip
   SCIP_HASHMAP*                          consmap;                     //to map the constraints from scip to relaxscip

   SCIP_VARDATA*                           vardata;                     //contains variable data, including in which constraints it's found
   SCIP_ProbData*                          probdata;                    //contains constraint data, identify slot vs start conss, and also which variables it contains
   SCIP_RELAXDATA*                         relaxdata;                   // not yet used, but can be part of the struct SCIP_RelaxData

   SCIP_CLOCK*                             varslottime;                 //to help us record the time

   FILE*                                   file;                        
   
   SCIP_Bool                               success;
   SCIP_Bool                               valid;

   SCIP_SOL**                              sols;

   relaxdata = SCIPrelaxGetData(relax);
   SCIP_CALL(SCIPallocBlockMemory(scip , &relaxdata));
   assert(relaxdata != NULL);


   /*************************************************************************************************/
   /*we start with creating our relaxed scip instance, where the variable and constraints are mapped*/
   /*************************************************************************************************/
   SCIP_CALL( SCIPcreate(&relaxscip));
   valid=FALSE;
   SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(relaxscip), SCIPgetNVars(scip)) );
   SCIP_CALL(SCIPcopy(scip,relaxscip,varmap,consmap,"relaxscip",FALSE,FALSE,FALSE,FALSE,&valid));
   
   SCIP_VAR** origvars = SCIPgetVars(scip);
   SCIP_VAR** vars = SCIPgetVars(relaxscip);
   SCIP_CONS** conss = SCIPgetConss(relaxscip);
   int nconss = SCIPgetNConss(relaxscip);
   int nvars = SCIPgetNVars(relaxscip);
   SCIP_Real upperbound = 0;
   // printf("**************%f***********",SCIPgetNCountedFeasSubtrees(relaxscip));

   SCIP_CALL( SCIPcreateClock(relaxscip, &varslottime) );                     //* start time counting*  
   SCIP_CALL(SCIPstartClock(relaxscip,varslottime));

   /**************************************************************************************************************/
   /*First,                                                                                                      */
   //*the probdata: where we get to identify the bad constraint we want to formulate(in our case, the slot conss) */
   //*the vardata: where we will get save the slot constraints on which the variable exists,                       */
   /*--along with the quotient of the obj to the nVarSlotConss                                                    */
   /***************************************************************************************************************/
                                     
   SCIPcreateprobdata(relaxscip,&probdata);     //*will be used to identify the #of slot constraints 
   printf("%d", SCIPgetNConss(relaxscip));
   int nSlotConss = SCIPgetNSlotConss(probdata);
   printf("%d", SCIPgetNSlotConss(probdata));

   SCIP_Real* origobj;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&origobj,nvars));


   for (int v = 0; v < nvars; v++)
   {
      SCIP_VAR* var = vars[v];
      origobj[v]= SCIPvarGetObj(var);

      vardata=NULL;
      SCIPvardataCreateLagrangian(relaxscip,vardata,&var,nSlotConss,v);        //*we create the vardata, containing the ids of the constraints containing the variable
      vardata=SCIPvarGetData(var);  
      if(upperbound<=SCIPvarGetObj(var))
      {
         upperbound = SCIPvarGetObj(var);
      }
   } 
   upperbound = upperbound * (nconss - nSlotConss);
   printf("%f",upperbound);  
   // SCIP_CALL(SCIPstopClock(relaxscip,varslottime));
   // SCIPinfoMessage(relaxscip, NULL, "Solving Time (sec) : %6f\n", SCIPgetClockTime(relaxscip, varslottime));


   SCIP_SOL* bestsol ;
   SCIP_Real* dualmultipliers;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&dualmultipliers,nSlotConss));   
                                           
   SCIP_Real sumofduals = 0;   
   SCIP_Real stepsize = 0.0000;
   SCIP_Real sqsum = 0;
   SCIP_Real sqrtsum = 0;
   SCIP_Real C = 2;


   SCIP_Real* subgradients;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&subgradients,nSlotConss));

   /******************************************************************************************************************/
   /*Next, we will do the initial iteration of finding the dual mulpliers of each slot conss, and their sum(dualsum) */ 
   /* In the end, we will subtract this sum from the objective of the function.                                      */
   /* It's initial, because while we would search for more dual multipliers to solve the Lagrangian relaxation       */
   /******************************************************************************************************************/
  
   for ( int r = 0; r < nSlotConss; ++r)
   {
            // printf("*******************%f\n",subgradients[r]);
      SCIP_CONS* cons = conss[r]; 
   
      dualmultipliers[r]=SCIPconsGetMultiplier(relaxscip,&cons, 0,0,0,true,0);           //returns the minumum
      dualmultipliers[r] = 0;
      sumofduals+=dualmultipliers[r];                    //adds the negative of the minimum in each iteration
      // printf("(%s,%f) \n",SCIPconsGetName(cons), dualmultipliers[r]);
        
   }

   
   int niters = 2250;
   int stoppingiter=0;
   
   /**solvals is used for storing solutions in an iteration. where as bestsolvals will store the solution with the best objective value*/
   SCIP_Real* solvals;
   SCIP_Real* bestsolvals;
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&solvals,nvars+1));
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&bestsolvals,nvars+1+niters));

   bestsolvals[nvars] = -10000000000000000;
   // printf("%f",bestsolvals[nvars+1]);
   
   // SCIP_CALL(SCIPstopClock(relaxscip,varslottime));
   // SCIPinfoMessage(relaxscip, NULL, "Solving Time (sec) : %6f\n", SCIPgetClockTime(relaxscip, varslottime));
    
   /*add all the duals that are added onto the variabls under sumofaddonvars*/
   SCIP_Real sumofaddonvars=0;
   SCIP_Real percent;
   SCIP_Real percent2;
   int counter=0;

   SCIP_Real sumofsqsubgrad=0;

   
   stepsize = 0.25;
   /*Now we can start with our interation to maximize the dualmultipliers while minimizing the reformulated SCIP instance*/
   for(int k =  0; k < niters; ++k)
   {  
      
      // stepsize = 10*(1/(0.5*(k+1)));
      // printf("%f\n\n",stepsize);
      sumofaddonvars = 0;       
      SCIP_CALL(SCIPfreeTransform(relaxscip));
      /*******************************************************************************************************/
      /* The reformulation of the problem can be written as follows                                          */
      //*>>>>>>>>>>>>>>>>>> min sum { (w[i]+sum{dual[j]})}x[i]-sum{dual[r]} <<<<<<<<<<<<                     */
      /*where i is nvars, j is nVarSlotConss, and r is nSlotConss for our case *******************************/
      /*******************************************************************************************************/
      SCIPvarchangeDuals(relaxscip,&vars,dualmultipliers,origobj);
      SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,-1*sumofduals));
      // printf("*****************************upperbound*********************---> %f",SCIPgetUpperbound(relaxscip));
      // SCIP_CALL(SCIPprintOrigProblem(relaxscip, file, "lp", FALSE));
      
      SCIPsolveiteration(relaxscip,nSlotConss,&subgradients,2,&stepsize,&bestsolvals,&upperbound, k);
      //prinf("\t\t\t\t%fUpperbound \n",upperbound);
           
      SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(relaxdata->bestsolvals), bestsolvals, nvars+1));
      // printf("\n best obj = %f \n",bestsolvals[nvars]);


      SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,sumofduals));
    
      sumofduals = 0;
      for ( int r = 0; r < nSlotConss; ++r)
      {  
         SCIP_CONS* cons = conss[r]; 
         // printf("--subgrad %f--",subgradients[r]);
         SCIP_Real subgradient = subgradients[r];
         sumofsqsubgrad += subgradients[r]*subgradients[r];
      } 

      for ( int r = 0; r < nSlotConss; ++r)
      {  
         SCIP_CONS* cons = conss[r]; 
         // printf("--subgrad %f--",subgradients[r]);
         SCIP_Real subgradient = subgradients[r];
         dualmultipliers[r]=SCIPconsGetMultiplier(relaxscip,&cons,subgradient,C,stepsize,false,dualmultipliers[r]);           //returns the minumum
         sumofduals+=dualmultipliers[r];                    //adds the negative of the minimum in each iteration
         //prinf("(%s,%f, sumofduals %f) \n",SCIPconsGetName(cons), dualmultipliers[r],sumofduals);
      }

      
      

      ++stoppingiter;
      if(bestsolvals[nvars]!=bestsolvals[nvars+k+1]){++counter;}
      else{counter=0;}
      if(counter==10){ break; } 

      if((bestsolvals[nvars+k+1])-)
   }

   SCIP_CALL(SCIPstopClock(relaxscip,varslottime));
   SCIPinfoMessage(relaxscip, NULL, "Solving Time (sec) : %f\n", SCIPgetClockTime(relaxscip, varslottime));

   FILE* saveniter;
   saveniter = fopen("values.txt","w");
   fprintf(saveniter,"%d\n",stoppingiter);
   fclose(saveniter);

   FILE* savebestsols;
   for(int v=nvars+1; v<nvars+1+stoppingiter; ++v)
   {
      // prinf("(%s bsv= %f\n", SCIPvarGetName(vars[v]),bestsolvals[v]);
      savebestsols = fopen("values.txt","a");
      fprintf(savebestsols,"%f\n", bestsolvals[v]);
      // fputs("This is testing for fputs...\n",were);
      fclose(savebestsols);
   }

   /*
   for(int v=0; v<nvars; ++v)
   {
      SCIP_VAR* var = vars[v];
      // printf("orobj %f|",origobj[v]);
      // vardata = SCIPvarGetData(var);
      // SCIP_CALL(SCIPVaraddDualMultiplier(relaxscip,&var,dualmultipliers));
      // printf("%f",SCIPvarGetQuotient(vardata));
      // vardataDelete(relaxscip,&vardata);
   }


   */   

   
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
   /*lint --e{715}*/
   
   // SCIPABORT();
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
#if 0
   /* use SCIPincludeRelax() if you want to set all callbacks explicitly and realize (by getting compiler errors) when
    * new callbacks are added in future SCIP versions
    */
   SCIP_CALL( SCIPincludeRelax(scip, RELAX_NAME, RELAX_DESC, RELAX_PRIORITY, RELAX_FREQ, RELAX_INCLUDESLP,
         relaxCopylagr, relaxFreelagr, relaxInitlagr, relaxExitlagr, relaxInitsollagr, relaxExitsollagr, relaxExeclagr,
         relaxdata) );
#else
   /* use SCIPincludeRelaxBasic() plus setter functions if you want to set callbacks one-by-one and your code should
    * compile independent of new callbacks being added in future SCIP versions
    */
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
#endif

   /* add lagr relaxator parameters */
   /* TODO: (optional) add relaxator specific parameters with SCIPaddTypeParam() here */

   return SCIP_OKAY;
}
