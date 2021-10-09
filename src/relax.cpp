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
#include <time.h>
#include <chrono>
#include <iostream>
#include "relax_lagr.h"
#include "scip/scipdefplugins.h"
#include "scip/scip.h"
#include "scip/cons_setppc.h"
#include "scip/scip_mem.h"
#include "scip/scip_prob.h"
//#include "../../examples/Binpacking/src/vardata_binpacking.h"
//#include "scip/struct_cons.h"

#include "scip/def.h"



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
};

/*Using ProbData as a memory location for the constraints*/
struct SCIP_ProbData
{
   SCIP_VAR**           vars;
   int                  nvars;
   SCIP_CONS**          SlotConss;                    //array with all slot constraits. i.e. those starting with 'c' or 'C' or 's' (slot.) 
   int                  nSlotConss;                   // number of slot constraints.
   SCIP_CONS**          StartConss;                   // array with all start constraits. i.e. those starting with 'F' or 'f'.
   int                  nStartConss;                  // number of start constraints. 
   SCIP_Real*           dualmultipliers;                          //lambda related with the slot constraint
};

static
SCIP_CONS ** SCIPconsGetSlotConss(
SCIP_ProbData* probdata
){
    return probdata->SlotConss;
 }

static
SCIP_CONS ** SCIPconsGetStartConss(
SCIP_ProbData* probdata
){
    return probdata->StartConss;
 }

static
int SCIPconsGetnSlotConss(
SCIP_ProbData* probdata
){
    return probdata->nSlotConss;
 }

static
int SCIPconsGetnStartConss(
SCIP_ProbData* probdata
){
    return probdata->nStartConss;
 }

static
SCIP_Real* SCIPconsGetDualSlotconss(
SCIP_ProbData* probdata
){
   return probdata->dualmultipliers;
}

struct SCIP_VarData
{
   
	SCIP_CONS**          VarConss;                     /** array with all constraints where the var is occuring */
	int                  nVarConss;                    /** number of constraints in VarConss */
	SCIP_CONS**          VarSlotConss;                 /** array only with the slotconstraints where the var is occuring */
	int                  nVarSlotConss;                /** number of slotconstraints in (slot)VarConss */   
	SCIP_CONS*           VarStartConss;                /** VarStartConss where the var is occuring */
	int                  nVarStartConss;               /** number of VarStartConsss in VarConss  (must be = 1)*/
   //SCIP_Real            relaxobj;                     /**stores the relax object of the new scip*/
   SCIP_Real*           subgradients;

};

static
SCIP_CONS** SCIPvardataGetConss(
	SCIP_VARDATA* vardata     /**< variable data */
)
{
	return vardata->VarConss;
}

/** get number of constraints */
static
int SCIPvardataGetnVarConss(
	SCIP_VARDATA* vardata     /**< variable data */
   
)
{
	return vardata->nVarConss;
}
static
int SCIPvardataGetnVarSlotConss(
	SCIP_VARDATA* vardata     /**< variable data */
)
{
	return vardata->nVarSlotConss;
}
/** End: parked methods */
// static
// SCIP_Real SCIPvardataGetrelaxobj(
// 	SCIP_VARDATA* vardata     /**< variable data */
// )
// {
// 	return vardata->relaxobj;
// }


/*
 * Local methods
 */

/* put your local methods here, and declare them static */

/*
 * Callback methods of relaxator
 */

/* TODO: Implement all necessary relaxator methods. The methods with an #if 0 ... #else #define ... are optional */

/** copy method for relaxator plugins (called when SCIP copies plugins) */
#if 0
static
SCIP_DECL_RELAXCOPY(relaxCopylagr)
{  /*lint --e{715}*/
   SCIPerrorMessage("method of lagr relaxator not implemented yet\n");
   SCIPABORT(); /*lint --e{527}*/

   return SCIP_OKAY;
}
#else
#define relaxCopylagr NULL
#endif

/** destructor of relaxator to free user data (called when SCIP is exiting) */

SCIP_DECL_RELAXFREE(relaxFreelagr)
{  /*lint --e{715}*/
   //SCIPerrorMessage("start executing lagr\n");
   SCIP_RELAXDATA* relaxdata;
   
   SCIPfreeBlockMemory(scip, &relaxdata);

   
   
   return SCIP_OKAY;
}


/** initialization method of relaxator (called after problem was transformed) */

static
SCIP_DECL_RELAXINIT(relaxInitlagr)
{  /*lint --e{715}*/
    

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
{  /*lint --e{715}*/
   //SCIP_ProbData* probdata;
   SCIP* relaxscip;
   SCIP_HASHMAP* varmap;
   SCIP_HASHMAP* consmap;

   SCIP_VAR** vars = SCIPgetVars(scip);
   SCIP_CONS** conss = SCIPgetConss(scip);
   SCIP_VAR** varbuffer;
   SCIP_Bool success;
   SCIP_Bool boundconstraint;
   
   
   
   
   SCIP_RELAXDATA* relaxdata;
   SCIP_ProbData* probdata;
   SCIP_VARDATA* vardata;
   
   SCIP_CONS** VarConss;
   SCIP_CONS** SlotConss;
   SCIP_CONS** StartConss;
   
   SCIP_Real relaxobj;
   SCIP_Real lambda = 0;
   SCIP_Real * dualsolval;

   int nVarConss = 0;
   int nStartConss =0;
   int nSlotConss = 0;

   int nvars = SCIPgetNVars(scip);
   int nconss = SCIPgetNConss(scip);

   int t=0;
   using std::cout;
   FILE * file;
   //SCIP_CALL(SCIPprintOrigProblem(scip, file, "lp", FALSE ));

   for (t=0; t<nconss; t++)
      {
         
         SCIP_CONS* cons = conss[t];
         const char * consname = SCIPconsGetName(conss[t]);
         char firstchar=*consname;
         
         if(firstchar == 'c'||firstchar=='s') 
         {  
            nSlotConss++;
         }       
         
         else if (firstchar == 'F'||firstchar=='f')
         {
            nStartConss++;
         }
      
      }
   assert(nStartConss+nSlotConss==nconss);      //making sure we get the right number.


   /*allocated a new memory for SlotConstraints, StartConstraints and their size*/
   SCIP_CALL(SCIPallocBufferArray(scip, &SlotConss, nSlotConss));
   SCIP_CALL(SCIPallocBufferArray(scip, &StartConss, nStartConss));
   
   nStartConss =0;
   nSlotConss = 0;
   for (t=0; t<nconss; t++)
      {
         
         SCIP_CONS* cons = conss[t];
         const char * consname = SCIPconsGetName(conss[t]);
         //std::cout<<"\n"<<consname[0];
         char firstchar=*consname;
         //std::cout<<"\n"<<firstchar;
         
         if (firstchar == 'c'||firstchar =='s')
         {  
            SlotConss[nSlotConss]=cons;
            nSlotConss++;
            
         }       
         else if (firstchar == 'F'||firstchar=='f')
         {
            StartConss[nStartConss]=cons;
            nStartConss++;
         }
      
      }
   cout<<"nslot"<<nSlotConss<<"\n";
   cout<<"nstart"<<nStartConss<<"\n";
   SCIP_CALL(SCIPallocBlockMemory(scip, &probdata));
   SCIP_CALL(SCIPallocBlockMemoryArray(scip, &(probdata->SlotConss), nSlotConss));
   SCIP_CALL(SCIPallocBlockMemoryArray(scip, &(probdata->StartConss), nStartConss));
   SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(probdata->SlotConss), SlotConss, nSlotConss));
   SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(probdata->StartConss), StartConss, nStartConss));
   probdata->nStartConss = nStartConss;           //save this to the probdata
   probdata->nSlotConss = nSlotConss;
 
   // int x = SCIPconsGetnSlotConss(probdata);
   // printf("\n  x= nconss = %d",SCIPconsGetnSlotConss(probdata));

/** 
   //"afterwards taken and adapted from Christopher's heurdata.c"
 
/** 
 * For the next code, we want to find the constraints that are connected with a certain variable, for example x_1_1. We create three for loops, first one is for the variables, for eg. x_1_1.
 * after that we start a second loop for the constraints, let's say for C1, and we go through all the variables connected with this cons. Third loop will go through the variable in step 2 
 * one by one and then compares it with the original var, x_1_1. If true(the indexes are the same), the constrait will be saved in the array designated, constraintarray or better name, varconss. 
*/

/** 
 * The second part of the loop will be to separate the constraints attached with our variable, for example, c1,c2,F1. For this we create a for loop with size equaling to 3(for the ex.)
 * we create an if condition that checkes if the cons starts with c or F. If c, then we create and allocate it to an array called "slotconstraintarray", else, "VarStartConssarray".
 * We assure that one variable is only found in one of the start constraints with an assert function. 
 * All of these will be saved under the vardata!
 * 
*/ 
    //const auto t_start = std::chrono::system_clock::now();
    auto start = std::chrono::system_clock::now();
   //time_t begin = time(NULL);
   //SCIP_CALL(SCIPallocBufferArray(scip, &var, nvars ));
   int i;
   for ( i = 0; i < nvars; i++)
   {
      
      SCIP_VAR* var = vars[i]; //prints just locations
      int varindex = SCIPvarGetIndex(var); //prints 51,89,90, 91, ..101
      assert(varindex!= NULL);
      
      SCIP_CALL(SCIPallocBufferArray(scip, &VarConss, nconss ));
    
      int c;
      for (c = 0; c < nconss; c++)
      {
         
         SCIP_CONS* cons = conss[c];
         int nconsvars;
         /** request number of variables of constraint [c] */
			SCIP_CALL(SCIPgetConsNVars(scip, cons, &nconsvars, &success));
         if (!success)
				abort();
         /** allocate memory for the varbuffer arrays of the size of "nconsvars" */
			SCIP_CALL(SCIPallocBufferArray(scip, &varbuffer, nconsvars));
         /** collect constraint variables in array "varbuffer" */
			SCIP_CALL(SCIPgetConsVars(scip, cons, varbuffer, nconsvars, &success));
      	/** If no success, abort process */
			if (!success)
				abort();
         int v;   
			/** loop over constraint variables and compare varindices */
			for (v = 0; v < nconsvars; ++v)
			{
      		SCIP_VAR* varx = varbuffer[v];
      		int varindexx = SCIPvarGetIndex(varx);
            assert(varindexx != NULL);

				/** if var[i] is in cons[c], write conspointer in VarConss and increase nVarConsscounter */
				if (varindex == varindexx) {
					
					VarConss[nVarConss] = cons;
					nVarConss++;
				}
				else {
					//printf("varindex != varindexx\n");
				}
            
			}
                  
      }
      /**Begin: copy constraintdata in vardata */

      SCIP_CALL(SCIPallocBlockMemory(scip , &vardata));     /** allocate memory for vardata*/
      /**allocate memory for VarConss in (struct) vardata */
      SCIP_CALL(SCIPallocBlockMemoryArray(scip, &(vardata->VarConss), nVarConss));
      /** copy array "constraintsarry" to vardata */
      SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(vardata->VarConss), VarConss, nVarConss));


      vardata->nVarConss = nVarConss;  /**copy nVarConss to VarData */
      

      /**End: copy constraintdata in vardata */

      /**Begin: create VarStartConss and slotconstraintarray and copy them to vardata */
      SCIP_CONS* VarStartConss = NULL;
      SCIP_CONS** VarSlotConss;

      /**allocate memory for the VarSlotConss of the size of "nconss"*/
      SCIP_CALL(SCIPallocBufferArray(scip, &VarSlotConss, nconss));
    
      int nVarSlotConss = 0;
      int nVarStartConss = 0;

      int e;
      for (e = 0; e<nVarConss; ++e)
      {

         SCIP_CONS* cons = VarConss[e];
         assert(cons != NULL);
         char *ptr = SCIPconsGetName(cons);
         //printf("[var %i %s, cons %i %s] \n", i,varname, c, ptr); 
         char firstchar = *ptr;
         //printf("%c ," , firstchar);

         if(firstchar == 'c'||firstchar=='s') 
         {
            VarSlotConss[nVarSlotConss] = cons;
            nVarSlotConss++;
            
         }
         else if (firstchar == 'F'||firstchar=='f')
         {
            VarStartConss = cons;
            nVarStartConss++;
         }
         else
         {
            printf("Error format constraint");
            assert(0);  /**abort if this happens*/
         
         }
         // int f;
         // for (f = 0; f < nVarSlotConss; f++)
         // {
         //    printf("var %s, in cons %s, weight %f \n", SCIPvarGetName(vars[i]), SCIPconsGetName(VarSlotConss[f]), SCIPvarGetObj(vars[i]));
         // }
         
      }
      
      
      /** allocate memory for VarSlotConss in vardata */
      SCIP_CALL(SCIPallocBlockMemoryArray(scip, &(vardata->VarSlotConss), nVarSlotConss));

      /** copy array "VarSlotConss" to vardata */
      SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(vardata->VarSlotConss), VarSlotConss, nVarSlotConss));
      

      /**there must be exactly one VarStartConss*/
      assert(nVarStartConss == 1);

      /**copy "VarStartConss" to vardata */
      vardata->VarStartConss = VarStartConss;

      vardata->nVarStartConss = nVarStartConss;
      vardata->nVarSlotConss = nVarSlotConss;



      
      
      //cout<<"\n nvarconss is ="<<SCIPvardataGetnVarConss(vardata);
    //  assert(vardata != NULL);
      
      //nVarSlotConss =  SCIPvardataGetnVarSlotConss(vardata);
    
      /*Get the relaxed obj*/
      //vardata = SCIPvarGetData(var);
      // lambda = 0.1;
      // relaxobj = SCIPvarGetObj(var) + nVarSlotConss * lambda  ;          //cout<<"relaxobj for var\n"<<relaxobj; gives   -ve answers, please check later
      // //cout<<"\n relaxobj for var"<<relaxobj; 
      // relaxobj += nVarSlotConss * lambda;

      // SCIP_CALL(SCIPduplicateMemory(scip,&(vardata->relaxobj), relaxobj));
      // vardata->relaxobj =relaxobj;     
      // cout<<"\n var"<<SCIPvarGetName(var)<<"       with no of constraints "<<SCIPvardataGetnVarSlotConss(vardata)<<"        old obj value"<<SCIPvarGetObj(var)<<"       new relaxobj "<<relaxobj;
     
      // cout<<"\n obj + new lambda * nvarslotconss =" <<relaxobj<<"\n";


      SCIPvarSetData(var,vardata); 
   
      /**End: create VarStartConssarray and slot constraintarray and copy them to vardata */

      /** free arrays */
      SCIPfreeBufferArray(scip, &VarConss);
      SCIPfreeBufferArray(scip, &VarSlotConss);
      SCIPfreeBufferArray(scip,varbuffer);

      /**reset variablecounters */
      nVarConss = 0;
      nVarStartConss = 0;
      nVarSlotConss = 0;
      relaxobj = 0;
      
      

      

      /** set the vardata for the variable in the loop */ 
     
   }
   auto end = std::chrono::system_clock::now();

  
   printf("Time taken for the process of identifying the constraint for each variable is %5f seconds",end-start );

   SCIP_CALL( SCIPcreate(&relaxscip));
   //SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(relaxscip), SCIPgetNVars(scip)));
   
   success = FALSE;
   
   SCIP_CALL( SCIPcopy(scip, relaxscip, NULL, consmap, "relaxscip", FALSE, FALSE, FALSE, FALSE, &success ));
   //cout<<"just getting the name of the relaxvar"<<SCIPvarGetName(SCIPgetVars(relaxscip)[1]);

   SCIP_VAR** lagrvars =SCIPgetVars(relaxscip);
   SCIP_CONS** lagrconss = SCIPgetConss(relaxscip);

//   lambda = 50;
   

   /* below, we have created the dual multipliers as an array and not just a fixed number. We will use the formula of the 0-th iteration(first one) of the r-th lambda(corrosponding to the slot conss) as:
   lambda(^0)(_r)=min(j \in J) of  { (obj of the j-th   variable)/(the number of non-zero variables in the j-th column)  } 
   
   The way we do it will be, along each slot constraint, we would be comparing the minimum value (min) among a list of quotients(compare[j]). 
   For the quotient, we need the consvars(variables found in the slot and thier objective value), and the non-zero vaiables in the column the consvars are located. 

   compare[j]=consvarobj/SCIPvardataGetnVarSlotConss(vardata);

   we intialize min with a big number and compare it with the j-th compare value. 

   */ 

      
   SCIP_Real dualmultipliers[SCIPconsGetnSlotConss(probdata)];     //the size of the dualmultipliers array is same as the no of slot constraints. 
   SCIP_Real sumofduals=0;                                         //will be used to save the sum of the dual multipliers
   for ( int r = 0; r < SCIPconsGetnSlotConss(probdata); r++)
   {
      // SCIP_Real min=1000000000000;                                   //we take a very big number for a comparision that will happen later on                         
      //cout<<"Cnconss"<<SCIPconsGetnSlotConss(probdata)<<"\n";
      SCIP_CONS* cons = conss[r];
      
      
      int nconsvars;
      SCIP_CALL(SCIPgetConsNVars(scip,cons,&nconsvars,&success));
      SCIP_CALL(SCIPgetConsVars(scip,cons,varbuffer,nconsvars,&success));

      SCIP_Real compare[nconsvars];

      for(int j=0;j<nconsvars;j++)
      {
         SCIP_VAR* consvar= varbuffer[j];
         vardata = SCIPvarGetData(consvar);
         SCIP_Real consvarobj=SCIPvarGetObj(consvar);
         compare[j]=consvarobj/SCIPvardataGetnVarSlotConss(vardata);
         //cout<<"the j-th dual of the dualmultipliers["<<j<<"] is"<<compare[j]<<"\n";
         if (compare[j]<min)
         {
            
            min = compare[j];
         }

      }
      
         
      dualmultipliers[r]=min;
      sumofduals-=min;
      //cout<<"the dual multiplier is "<<dualmultipliers[r]<<"\n";
      
   } 
   
   /*
   
   In the next step, we reformulate the problem by adding the dual multipliers to the objective value of the variable. 
   In order to do that, we use the nVarSlotConss to loop over the variable, so we can add the dualmultipliers associated with this variable. 
   We intialize dualsum =0 and then add the dualmultipliers in the loop. 
   we then make it part of the reformulation by using the funtion, SCIP_CALL(SCIPaddVarObj(relaxscip,lagrvar,dualsum));

   example would be like min (obj[1]+dualsum)*x[1] where dualsum=sum(dualmulpliers[r]) where r=[0,nslotconst]. 

   */

   for (int v=0; v<nvars; v++)
   {
      SCIP_VAR* var = vars[v];
      SCIP_VAR* lagrvar = lagrvars[v];
      vardata = SCIPvarGetData(var);
      SCIP_Real relaxobj = SCIPvarGetObj(var);
      SCIP_Real dualsum = 0;
      int nVarSlotConss = SCIPvardataGetnVarSlotConss(vardata);

      for ( int j = 0; j < nVarSlotConss; j++)
      {
         SCIP_CONS** VarSlotConss =vardata->VarSlotConss;
         SCIP_CONS* varslotcons = VarSlotConss[j];
          
         const char * varslotconsname = SCIPconsGetName(varslotcons);
         
         int nSlotConss = SCIPconsGetnSlotConss(probdata);
         SCIP_CONS** SlotConss = SCIPconsGetSlotConss(probdata);

         for(int r=0; r<nSlotConss; r++)
         {
            SCIP_CONS* cons = conss[r];
            const char* consname = SCIPconsGetName(cons);
            if(strcmp(consname,varslotconsname)==0)
            {
               dualsum+=dualmultipliers[r];
               //cout<<" dualsum "<<dualsum;
            }
            else
            {
               continue;
            }
         }
      }
      //relaxobj += sum;
      //cout<<" sum "<<dualsum<<" and new obj is "<<relaxobj+dualsum<<"\n";

      SCIP_CALL(SCIPaddVarObj(relaxscip,lagrvar,dualsum));
      //cout<<"\n var"<<SCIPvarGetName(var)<<"       found in "<<SCIPvardataGetnVarSlotConss(vardata)<<" constraints"<<"       old obj "<<SCIPvarGetObj(var)<<"           new relaxobj is "<<relaxobj+sum;

   }
   //SCIPprintTransProblem(relaxscip,file,"lp",FALSE);
   // SCIP_Real slotlambda;



   // for ( i = 0; i < SCIPgetNVars(scip) ; i++)
   // {     
   
   //    SCIP_VAR* var =vars[i];
   //    SCIP_VAR* lagrvar = lagrvars[i];
      

   //    vardata = SCIPvarGetData(var);
   //    const char * name = SCIPvarGetName(var);


   //    relaxobj = SCIPvarGetObj(var);          //cout<<"relaxobj for var\n"<<relaxobj; gives   -ve answers, please check later

           
      
      
   //    slotlambda = SCIPvardataGetnVarSlotConss(vardata) * lambda;
   //    relaxobj += slotlambda;

   //    SCIP_CALL(SCIPaddVarObj(relaxscip, lagrvar, slotlambda));
   //    cout<<"lambda="<<lambda;
   //    cout<<"\n var"<<SCIPvarGetName(var)<<"       found in "<<SCIPvardataGetnVarSlotConss(vardata)<<" constraints"<<"       old obj "<<SCIPvarGetObj(var)<<"           new relaxobj is "<<relaxobj;


     

   // }
   
    
   /*delete all the slot constraints*/
   for(i = 0; i<SCIPconsGetnSlotConss(probdata); ++i)                     
   { 
      SCIP_CONS* cons = SCIPgetConss(relaxscip)[i];
      SCIP_CALL(SCIPdelCons(relaxscip,cons));                                              
      
   }
   assert(SCIPgetNConss(relaxscip)!=0);                     //cout<<"\n nconss for the relaxscip"<<SCIPgetNConss(relaxscip)<<"\n";
   
  
   //SCIP_Real negativesumoflambdas = - 1 * SCIPconsGetnSlotConss(probdata)*lambda;
   SCIP_SOL** sols;
   SCIP_SOL* bestsol;
   int nsols;
   int s;
   SCIP_Real* vals;
   
   SCIP_CALL(SCIPaddOrigObjoffset(relaxscip,sumofduals));        //we have added the negative of the sum of the dual multipliers
   SCIP_CALL( SCIPtransformProb(relaxscip));                      //transform the problem.
   SCIP_CALL(SCIPsolve(relaxscip));                                  //solves the problem. 
   sols = SCIPgetSols(relaxscip);                                    //get the solutions.
   nsols = SCIPgetNSols(relaxscip);                                  //gets the number of solutions
   bestsol = SCIPgetBestSol(relaxscip);
   // SCIP_CALL(SCIPprintBestSol(scip,file,FALSE));
   //FILE * file;
   const char * relaxlagr;
   
   SCIP_CALL(SCIPprintOrigProblem(relaxscip, file, "lp", FALSE ));
   /*making sure the solution is feasible*/
   for (s=0; s<nsols;++s)
   {
      SCIP_Bool feasible;
      SCIP_SOL* sol;
      //cout<<"\nsolution"<<s<<" is "<<(SCIPgetSolTransObj(scip, sol)-SCIPconsGetnSlotConss(probdata)*lambda);


      /* the soultion should be sorted w.r.t. the objective function value */
      assert(s == 0 || SCIPisFeasGE(relaxscip, SCIPgetSolOrigObj(relaxscip, sols[s-1]), SCIPgetSolOrigObj(relaxscip, sols[s])));

      sol=sols[s];
      assert(sol!=NULL);

      SCIP_CALL(SCIPcheckSolOrig(relaxscip,sol,&feasible,FALSE,FALSE));

      if (!feasible)
      {
         cout<<"solution has a problem";
         continue;
      }
      
       
      /*printing the solution of the relaxscip*/
      SCIP_CALL(SCIPprintSol(relaxscip,sol, file, FALSE));
      //SCIP_CALL(SCIPprintOrigProblem(relaxscip, file, "lp", FALSE ));
      //SCIP_CALL(SCIPprintOrigProblem(scip, file, "lp", TRUE ));
      //SCIP_CALL(SCIPwriteLP(scip,relaxlagr));      

   }
 /*The next step would be to refine the problem through an iteration. This iteration will be on the dualmultipliers, the subgradients, and the stepsize*/
   SCIP_Real* subgradients[probdata->nSlotConss];
   for (int r = 0; r < probdata->nSlotConss; r++)
   {
      subgradients[r]==0;
      SCIP_CONS* cons = SlotConss[r];
      SCIP_VAR** consvars;
      int nconsvars;
      SCIPallocBufferArray(scip,varbuffer,nconsvars);
      
      SCIPgetConsNVars(scip,cons,&nconsvars,&success);
      SCIP_CALL(SCIPgetConsVars(scip,cons,varbuffer,nconsvars,&success));
      //SCIPgetSolVals(relaxscip,sols[0],nconsvars,varbuffer,vals);

      //SCIP_CALL( SCIPgetVarSols(relaxscip,nconsvars,varbuffer,vals));
      for(int v=0; v<nconsvars; v++)
      {
        const char* consvarname = SCIPconsGetName(varbuffer[v]);
        int val = SCIPgetVarSol(relaxscip,varbuffer[v]);
        //SCIP_Real consvarsol = (SCIPgetVarSol(relaxscip,consvar));
        //SCIP_Real consvarsol =  (relaxscip,sols[0],varbuffer[v]);
        
        cout<<"sol for "<<consvarname<<" is "<<val<<"\n";
        
      }
      SCIPfreeBufferArray(scip,varbuffer);
   }
   


   cout<<"are we done yet?";
/* The next step will working on finding a better */
   //SCIPsetMessagehdlrQuiet(relaxscip, TRUE);
   //SCIP_CALL(SCIPtransformProb(relaxscip));
   
   

   //creating variables for the relaxscip
   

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
   SCIP_CALL( SCIPsetRelaxCopy(scip, relax, relaxCopylagr) );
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
