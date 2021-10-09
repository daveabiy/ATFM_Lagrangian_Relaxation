#include "probdata_lagr.h"
#include "vardata_lagr.h"


#include <iostream>
#include <assert.h>
#include <stdlib.h>
#include <string.h>
/*Using ProbData as a memory location for the constraints*/
struct SCIP_ProbData
{
   SCIP_CONS**          SlotConss;
   SCIP_CONS**          StartConss;
   int*                 varids;                      /**<Ids for the variables found in the slot constraint*/
   int                  nSlotConss;                   // number of slot constraints.
   int                  nStartConss;
   SCIP_Real* upperbound;
   int                  nbadconss;
   int                  ngoodconss;
   int*                 badconss;
   int*                 goodconss;

};

int* SCIPslotgetvarids(
SCIP_ProbData* probdata
){
    return probdata->varids;
 }

SCIP_CONS** SCIPgetSlotConss(
SCIP_ProbData* probdata
){
    return probdata->SlotConss;
 }

int SCIPgetNSlotConss(
SCIP_ProbData* probdata
){
    return probdata->nSlotConss;
 }

SCIP_RETCODE GetNGoodandNbad(
   SCIP* scip,
   int* nbad,
   int* ngood,
   SCIP_PROBDATA** probdata

){
   // int nbad=0;
   // int ngood=0;
   SCIP_Bool success;
   SCIP_CONS** conss = SCIPgetConss(scip);
   for(int r=0; r<SCIPgetNConss(scip); r++)
   {
      SCIP_CONS* cons = conss[r];
      
      //Now we add the condition(criteria) for separating the good and bad constraints. Let's first try inequality as a bad constraint
      //first we get the number of good and bad constraints.

      if(SCIPconsGetLhs(scip,cons,&success)==-SCIPinfinity(scip))                        /*<We get the slot constraints based on the inquality*/
      {     
         ++(*nbad);
      }

      else
      {
         ++(*ngood);
      }
   } 
   printf("\n%d, %d, %d\n",*nbad, *ngood, SCIPgetNConss(scip));
   assert(nbad+ngood=SCIPgetNConss(scip));
   // SCIP_CALL(SCIPallocMemory(scip,probdata));
   // (*probdata)->nbad = *nbad;
   // (*probdata)->ngood = *ngood;
   //* we now store the ids of the constraints classified as good or bad. 


   return SCIP_OKAY;
}


/* here we create the probdata, which will be called for storage of values to the data*/
SCIP_RETCODE probdataCreate(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA**       probdata,           /**< pointer to problem data */
   SCIP_CONS**          SlotConss,
   // SCIP_CONS**          StartConss,
   int                   nSlotConss,
   int                   nStartConss   
   )       /**< number of slot constraints */
{
   assert(scip != NULL);
   assert(probdata != NULL);
   assert(SlotConss!=NULL);
   assert(nStartConss >= 0);
   assert(nSlotConss >= 0);

   /* allocate memory */
   SCIP_CALL( SCIPallocBlockMemory(scip, probdata) );
   // BMSclearMemory(*probdata);

   SCIP_CALL( SCIPallocBlockMemoryArray(scip, &(*probdata)->SlotConss, nSlotConss) );
   // BMSclearMemoryArray((*probdata)->SlotConss, nSlotConss);
   /* duplicate memory*/
   SCIP_CALL(SCIPduplicateBlockMemoryArray(scip, &(*probdata)->SlotConss, SlotConss, nSlotConss));           
   (*probdata)->nSlotConss = nSlotConss;
   (*probdata)->nStartConss = nStartConss;

   return SCIP_OKAY;
}

/* here we FREE the probdata*/
SCIP_RETCODE probdataFree(
   SCIP*                 scip,               /**< SCIP data structure */
   SCIP_PROBDATA**       probdata           /**< pointer to problem data */
   )
{
   assert(scip != NULL);
   assert(probdata != NULL);
   assert(*probdata!=NULL);

   /* free memory */
   if((*probdata)->SlotConss != NULL)
   {
      SCIPfreeBlockMemoryArray(scip, &(*probdata)->SlotConss, (*probdata)->nSlotConss);
   }
   if((*probdata)->StartConss != NULL)
   {
      SCIPfreeBlockMemoryArray(scip, &(*probdata)->StartConss, (*probdata)->nStartConss);
   }
   SCIPfreeBlockMemory(scip, probdata);
   
   return SCIP_OKAY;
}


/*We will create the probdata to have the slot constraints and the variables they hold withn them*/

SCIP_RETCODE SCIPcreateprobdata
(   SCIP*                  scip,
    SCIP_ProbData**        probdata
)
{
   SCIP_CONS** conss = SCIPgetConss(scip);
   int nconss = SCIPgetNConss(scip);
   int nSlotConss = 0;

   SCIP_Bool success;
   for (int t=0; t<nconss; t++)                             /* (3) */
   {

      SCIP_CONS* cons = conss[t];
      if(SCIPconsGetLhs(scip,cons,&success)==-SCIPinfinity(scip))                        /*<We get the slot constraints based on the inquality*/
      {
         // printf("%s)",SCIPconsGetName(cons));
         ++nSlotConss;  
      }
      //* To make sure that there is no misarrangmenets, we make sure that the slot and start constraints are clearly separated*//
      // else if(SCIPconsGetLhs(scip,cons,&success)==SCIPinfinity(scip))
      // {
      //    for (int i = t; i < nconss; i++)
      //    {
      //       SCIP_CONS* nextcons = conss[i+1];
      //       if (SCIPconsGetLhs(scip,nextcons,&success)==-SCIPinfinity(scip))
      //       {
      //          printf("oops");
      //          SCIPerrorMessage("\n********\tLagrangian Relaxation CAN'T BE USED!\t********* \n The problem has mixed it's inequality and equality(bad and good) constraints. Please rearrange with first bad then good\n");
      //          SCIPABORT();
      //          break;
      //       }
            
      //    }
      // } 
   }
   SCIP_CALL(SCIPallocMemory(scip,probdata));
   (*probdata)->nSlotConss = nSlotConss;
   return SCIP_OKAY;
}


/*************************************************************************************************/
/* This is a function that will take a constraint(slot), and computes the following formula      */
//*     >>dualMultiplier(cons)=min {SCIPvarGetQuotient for each of the variable in the cons}  */
/* the function returns this minimum value                                                       */
/**************************************************************************************************/
SCIP_Real SCIPconsGetMultiplier(SCIP* scip,SCIP_CONS** cons,SCIP_Real subgradient,SCIP_Real C, SCIP_Real stepsize,SCIP_Bool firstiteration, SCIP_Real dualval)
{
   
   SCIP_Real min;
   SCIP_Bool success;
   if(SCIPconsGetLhs(scip,*cons,&success)==-SCIPinfinity(scip))
   {
      if(firstiteration==true)
      {
         min = SCIPinfinity(scip);                                   //*we take a very big number for a comparision that will happen later on(i ust this as I'm not sure how to assing the infinity value in SCIP)                         
         SCIP_VAR** varbuffer;
         
         SCIP_VARDATA*  vardata;    

         int nconsvars;
         SCIP_CALL(SCIPgetConsNVars(scip,*cons,&nconsvars,&success));
         assert(nconsvars!=0);
         SCIP_CALL(SCIPallocBufferArray(scip, &varbuffer, nconsvars));
         SCIP_CALL(SCIPgetConsVars(scip,*cons,varbuffer,nconsvars,&success));
         if (!success)
            abort();
         if(nconsvars==0)
         {
            min = 0;                     //to make sure that if the constraint doesn't have any variables, the dual will be 0. 
         }
         else
         {
            SCIP_Real compare[nconsvars] = {0};
            for(int j=0;j<nconsvars;j++)
            {
               SCIP_VAR* consvar= varbuffer[j];
               vardata = SCIPvarGetData(consvar); 
               compare[j]=SCIPvarGetQuotient(vardata);
               
               if (compare[j]<min)
               {
                  
                  min = compare[j];

               }
            }
            if (min<0){min = 0;}     
         }    
         return min;              
      }

      else
      {
         
         min = dualval + subgradient*stepsize;
         
         if(min < 0)
         {
            //prinf("-ve min %f",min);
            return 0;

         }
         else
         {   
            //prinf("min %f = (subgradients[r]->%f*stepsize->%f *C->%f\n) = ",min,subgradient,stepsize,C);
            return min;
         }
      }
   }
}
      



/******************************************************************************************************************/
/* the next step would be to maximize over the Lagrangian dual Z(dual). This would give us the first iteration     */
//* subgradient^{0}_{r} = sum{x[v]}-1, where x[v] is the solution value of the variables founds in the r-th conss  */
/* the abover formula gives us the 0'th iteration of the subgradiant vector                                        */
/*******************************************************************************************************************/
SCIP_Real SCIPgetSubgradients(
   SCIP* relaxscip,
   SCIP_CONS* cons,
   SCIP_Real* solvals
  
){
   SCIP_VARDATA* vardata;
   SCIP_Real addsolval = -1;
   SCIP_Bool success;
   int nconsvars; 
   SCIP_VAR** varbuffer;
   FILE* filos;
   // SCIP_SOL* bestsol = SCIPgetBestSol(relaxscip);

   // SCIP_CALL(SCIPprintSol(relaxscip,bestsol,filos,FALSE));
   SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &success));
   if(nconsvars==0){return 0;}
   else
   {
      SCIP_CALL(SCIPallocBufferArray(relaxscip, &varbuffer, nconsvars));             /* (7) */
      /** collect constraint variables in array "varbuffer" */
      SCIP_CALL(SCIPgetConsVars(relaxscip, cons, varbuffer, nconsvars, &success));
      
      
      // printf("*he*\n");
      for (int j = 0; j < nconsvars; j++)
      {
         SCIP_VAR* consvar = varbuffer[j];
         vardata = SCIPvarGetData(consvar);
         
         const char * consvarname = SCIPvarGetName(consvar);
         //prinf("\t\t (%s,%f)\n",consvarname, solvals[SCIPvardataGetVarID(vardata)]);
         addsolval += solvals[SCIPvardataGetVarID(vardata)];   
         
      }
   }


   

   return addsolval;
}


#define btoa(x) ((x)?"true":"false")
void extract(char *s,char *t,char *d,int pos,int len)
{

   s=s+(pos-1);
   t=s+len;
   while(s!=t)
   {
   *d=*s;
   s++;
   d++;
   }
   *d='\0';


}
/*************************************************************************************************/
/*Copies the scip instance and then delete its slot constraints.                                 */
/*solve it afterwards and save the best solution under bestsol .                                 */
/*load an array that holds the solution value to each variable. SCIP_Real* solvals               */
/*if solution got better in the iteration, then we save all the sol and obj val in bestsolvals   */
/*************************************************************************************************/
SCIP_RETCODE SCIPsolveiteration(SCIP* scip,int nSlotConss,SCIP_Real** subgradients, SCIP_Real C, SCIP_Real* stepsize,SCIP_Real** bestsolvals,SCIP_Real* upperbound,int niter)
{
   SCIP*                                  lagrscip;
   SCIP_HASHMAP*                          varmap;
   SCIP_HASHMAP*                          consmap;
   
  
   int nvars = SCIPgetNVars(scip);
   // SCIP_Real C= 2;
   
   FILE* file;
   
   SCIP_CALL( SCIPcreate(&lagrscip));
   SCIP_Bool valid=FALSE;
   // SCIP_CALL( SCIPhashmapCreate(&varmap, SCIPblkmem(lagrscip), nvars) );
   SCIP_CALL(SCIPcopy(scip,lagrscip,varmap,consmap,"lagrscip",FALSE,FALSE,FALSE,FALSE,&valid));
   
   /*delete slot conss*/
   SCIP_CONS** conss = SCIPgetConss(lagrscip);
   for (int r = 0 ; r<nSlotConss; ++r)
   {
      SCIP_CONS* cons = conss[r];

      
      SCIP_CALL(SCIPdelConsLocal(lagrscip,cons));
   }
   // SCIPprintOrigProblem(lagrscip,NULL,"lp",FALSE);
   
   /*solves the problem only with the start constraints*/ 
   SCIPsolve(lagrscip);
   
   /*get the best solution*/
   SCIP_SOL* bestsol ;
   SCIP_SOL** sols;
   SCIP_Real* solvals;
   SCIP_CALL(SCIPallocBufferArray(lagrscip,&solvals,nvars+1));

   SCIP_Real* secondsolvals;
   SCIP_CALL(SCIPallocBufferArray(lagrscip,&secondsolvals,nvars+1));
   // SCIPallocCleanBuffer(lagrscip,&secondsolvals);
   
   bestsol = SCIPgetBestSol(lagrscip);
   // SCIP_CALL(SCIPprintBestSol(lagrscip,NULL,TRUE));

   /*store the solution in solvals so we can later export it to subgradient function*/
   SCIPgetSolVals(lagrscip,SCIPgetSols(lagrscip)[0],nvars,SCIPgetVars(lagrscip),solvals);                                   
   
   
   //prinf("\n");
   for (int v = 0; v<nvars-1; ++v)
   {
      SCIP_VAR* var = SCIPgetVars(lagrscip)[v];
      if( solvals[v] == 1 && solvals[v+1] == 1)
      {
         solvals[v] = 0;   
      }
      secondsolvals[v]=solvals[v];
      //prinf("(%s,%f,%f)\n",SCIPvarGetName(var), secondsolvals[v],SCIPgetVarSol(lagrscip,var));
     
      
   }

   /*to get a better upperbound*/
   SCIP_Real solobj;
   // SCIPgetFeasUpperbound(scip,&secondsolvals,&upperbound, &solobj, niter);
   
   /*if the obj value in this iteration is bette(in our case, higher), than the previous one, save the solution array and also it's obj value to the bestsolvals*/

   if(SCIPgetSolOrigObj(lagrscip,bestsol) > (*bestsolvals)[nvars])
   {
      for (int v = 0; v<nvars; ++v)
      {
         *(&(*bestsolvals)[v])=solvals[v];
         (*bestsolvals)[v] = secondsolvals[v];
      }
      *(&(*bestsolvals)[nvars]) = SCIPgetSolOrigObj(lagrscip,bestsol);
      // *stepsize = (*upperbound) - 5*SCIPgetSolOrigObj(lagrscip,bestsol);
      
   }
   else
   {
      // *stepsize = -10; 
   }
   //prinf("\t \t \tobj of sol %f, best sol %f", SCIPgetSolOrigObj(lagrscip,bestsol), (*bestsolvals)[nvars]);
   SCIP_Real sqsum = 0;

   /*get the subgradient for each slot constraint. i.e. sum all the solution values of the variables in the slot, and subtract 1*/
   for (int r = 0 ; r<nSlotConss; ++r)
   {
      SCIP_CONS* cons = SCIPgetConss(scip)[r];
      (*subgradients)[r] = SCIPgetSubgradients(scip,cons,solvals);
      sqsum+=(*subgradients)[r]*(*subgradients)[r];
      // //prinf("subgrad %f",(*subgradients)[r]);
      
   }
   
   *stepsize = 2*(SCIPgetSolOrigObj(lagrscip,bestsol)-C)/sqrt(sqsum);

   (*bestsolvals)[nvars+1+niter]=SCIPgetSolOrigObj(lagrscip,bestsol);
   printf("\n upp %f \t,sqsum =%f->%f, \tstpz=%f, \tsolobj= %f, \tbestsol = %f)\n", (*upperbound),sqsum,sqrt(sqsum),*stepsize, (*bestsolvals)[nvars+1+niter], (*bestsolvals)[nvars]);

   

   // bestsol = {0};

   
   SCIP_CALL(SCIPfreeTransform(lagrscip));
   return SCIP_OKAY;
}
              
/*to get a feasible upperbound*/
SCIP_RETCODE SCIPgetFeasUpperbound(SCIP* scip, SCIP_Real** solvals, SCIP_Real** upperbound, SCIP_Real* solobj, int niter)
{
   
   if(niter == 0)
   {
      // SCIP_CALL(SCIPfreeTransform(scip));
      // SCIP_PROBDATA* probdata;
      int nvars = SCIPgetNVars(scip);
      SCIP_VAR** vars = SCIPgetVars(scip);

      // for (int v = 0; v<nvars; ++v)
      // {
      //    (*solobj) += (*solvals)[v]*SCIPvarGetObj(vars[v]);
      //    printf("\t %f\n", (*solvals)[v]);
      // }
      // printf("UPP %f and solobj %f\n",*(*upperbound), (*solobj));
      
      
      for (int v = 0; v<nvars; ++v)
      {
      
         int Q = int(v/9);
         printf("%d, %f\n", Q, (*solvals)[v]);

         for (int j = 1; j<6-Q;++j)
         {
            printf("\t(%s,%f) with (%s,%f)\n",SCIPvarGetName(SCIPgetVars(scip)[v]),(*solvals)[v],SCIPvarGetName(SCIPgetVars(scip)[v+9*j]),(*solvals)[v+9*j]);
            if ((*solvals)[v] ==1 &&(*solvals)[v]==(*solvals)[v+9*j])
            {
               
               (*solvals)[v+9*j] = 0;
               (*solvals)[v+9*j+1] = 1;
               
            }
         }
         
      }
      
      *(*upperbound) = 0;
      for (int v = 0; v<nvars; ++v)
      {
         printf("\t\t\t%f",(*solvals)[v]);
         printf("\t(%s,%f)\n",SCIPvarGetName(SCIPgetVars(scip)[v]),(*solvals)[v]);
         (*(*upperbound)) += (*solvals)[v]*SCIPvarGetObj(vars[v]);
         // printf("\t (%f(*solvals)f)\n",SCIPvarGetObj(SCIPgetVars(scip)[v]),*upperbound);
         
      }
      printf("\t***UPPP %f \n",*(*upperbound));
      // probdata->upperbound = upperbound;
   }
   

   return SCIP_OKAY;
}

