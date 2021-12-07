#include "probdata_lagr.h"
#include "vardata_lagr.h"
#include "relax_lagr.h"


#include <iostream>
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "relax_lagr.h"
/*Using ProbData as a memory location for the constraints*/
struct SCIP_ProbData
{
   SCIP_CONS**          SlotConss;
   SCIP_CONS**          StartConss;
   int*                 varids;                      /**<Ids for the variables found in the slot constraint*/
   int                  nSlotConss;                   // number of slot constraints.
   int                  nStartConss;                  // number of start constraints.
   int                  nbadconss;
   int                  ngoodconss;
   int*                 badconss;
   int*                 goodconss;
   int                  allnconsvars;
   int*                 listnconsvars;
   int*                 listconsvarids;
   int*                 increasingorder;
   int*                 storenconsvars;                   //will store the nconsvars in good constraints in an increasing order
   int*                 arrangedgoodconss;                // will store the arranged cons ids(row numbers) according to the nconsvars
   

};

int* SCIPslotgetvarids(
SCIP_ProbData* probdata
){
    return probdata->varids;
 }
/*list the number of variable each bad constraint has. ex. 2  2  2  2  2  2  2  2  2  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3  3 */
int* SCIPlistnconsvars(
SCIP_ProbData* probdata
){
    return probdata->listnconsvars;
 }
 /*contains in order the list of varindexes found in each bad constraint: (non zero coloums in each row). Examples {0,10,1,11,2,12,...}*/
int* SCIPlistconsvarids(
SCIP_ProbData* probdata
){
    return probdata->listconsvarids;
 }
/*will store the nconsvars in good constraints in an increasing order*/ 
int* SCIPprobdataGetStorenconsvars(
SCIP_ProbData* probdata
){
    return probdata->storenconsvars;
 }

  /*will store the arranged cons ids(row numbers) according to the nconsvars*/
int* SCIPprobdataGetArrangedgoodconss(
SCIP_ProbData* probdata
){
    return probdata->arrangedgoodconss;
 }

  /* puts the SCIPlistnconsvars in increasing order: ex. 2  4  6  8  10  12  14  16  18  21  24  27  30  33  36  39  42  45  48  51  54  57  60  63  66  69  72  75  78  81  84  87  90  93  96  99*/
int* SCIPlistincreasing(
SCIP_ProbData* probdata
){
    return probdata->increasingorder;
 }

/* Number of bad constrains. To change this, only change the sign of the condition. eg. 36*/
int SCIPgetNSlotConss(
SCIP_ProbData* probdata
){
    return probdata->nSlotConss;
 }
/*sum of all nconsvars, used later for creating an array that collects the list of varids in each row. here all = 99*/
int SCIPgetallnconsvars(
SCIP_ProbData* probdata
){
       return probdata->allnconsvars;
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
(   SCIP*                  relaxscip,
    SCIP_ProbData**        probdata,
    SCIP_VAR***            varbuffers,  
    int**                   badconss,        //will contain the ids of those rows that will be relaxed. 
    int**                  goodconss,        //will contain the number of variable in each row of the good constraints, i.e. those that won't be relaxed. 
    int*                   saveindexes 
)
{
   FILE* prob;
   prob = fopen("probdata.txt","wr");
   int nconss = SCIPgetNConss(relaxscip);
   

   int nSlotConss = 0;
   int ngoodconss = 0;
   int id =0;
   SCIP_VAR** vars = SCIPgetVars(relaxscip);
   SCIP_CONS** conss = SCIPgetConss(relaxscip);
   SCIP_Bool success;
   for (int t=0; t<nconss; t++)                             /* (3) */
   {
      SCIP_CONS* cons = conss[t];
      if(SCIPconsGetLhs(relaxscip,cons,&success)==-SCIPinfinity(relaxscip))                        /*<We get the slot constraints based on the inquality*/
      {
         ++nSlotConss;  
      }
      else
      {
         ++ngoodconss;
      }
   }
   fprintf(prob,"%d nslot conss \n",nSlotConss);

   int allnconsvars=0;
   int nconsvars=0;
   int counter = 0; 
   int goodcounter = 0;
   int maxnconsvars = 0;            //to get the highest number of non-zero entries in the entire relaxed matrix. 
   int* storenconsvars;
   int* arrangedgoodconss;
   SCIP_CALL(SCIPallocBufferArray(relaxscip, badconss, nSlotConss));         //the badconss array will contain the row number of the bad conss  
   SCIP_CALL(SCIPallocBufferArray(relaxscip, goodconss, ngoodconss));
   SCIP_CALL(SCIPallocBufferArray(relaxscip, &storenconsvars, ngoodconss));
   SCIP_CALL(SCIPallocBufferArray(relaxscip, &arrangedgoodconss, ngoodconss));

   /*
      we first get the row numbers of the bad conss, and save to the array: badconss.
   */
   for(int r = 0; r<nconss; ++r)
   {
      SCIP_CONS* cons = conss[r];
      
      if(SCIPconsGetLhs(relaxscip,cons,&success)==-SCIPinfinity(relaxscip))                        /*<We get the slot constraints based on the inquality*/
      {
         (*badconss)[counter]=r;
         SCIP_CALL(SCIPgetConsNVars(relaxscip,cons,&nconsvars,&success));
         counter++;
         if(maxnconsvars<nconsvars){maxnconsvars=nconsvars;}
         allnconsvars+=nconsvars;
      }

      else
      {         
         SCIP_CALL(SCIPgetConsNVars(relaxscip,cons,&nconsvars,&success));
         storenconsvars[goodcounter]=nconsvars;
         (*goodconss)[goodcounter]=r;
         arrangedgoodconss[goodcounter]=r;
         goodcounter++;
         fprintf(prob, "%d ",nconsvars);
      }
   }
   fprintf(prob,"\n");

   //we now arrange the array in an increasing order, which will help us later on in creating a feasible solution. 
   for(int r = ngoodconss-1; r>=0; --r)
   {
      for(int t=0; t<r; ++t)
      {
         int temp = 0;
         int locator = 0;
         if(storenconsvars[t]>storenconsvars[t+1])
         {
            temp = storenconsvars[t];
            storenconsvars[t]=storenconsvars[t+1];
            storenconsvars[t+1]=temp;

            locator = arrangedgoodconss[t];
            arrangedgoodconss[t]=arrangedgoodconss[t+1];
            arrangedgoodconss[t+1]=locator;
         }
      }
   }    

   for(int r = 0; r<ngoodconss; ++r)
   {
      fprintf(prob," %d \t %d \n ",storenconsvars[r], arrangedgoodconss[r]);

   }
   /*
      Our first objective is to create an array, containing the non-zero variables 
      found in each bad conss. But instead of listing them in multiple rows, we list them just in one. 
      for example: slot1 have vars[0] and vars[10] non-zero and slot2 has vars[1] and vars[11]. 
      listconsvarids = {0,10,1,11, ...}
   */
   int* listconsvarids;   //examples {0,10,1,11,2,12,...} we use the 
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&listconsvarids,allnconsvars));
   
   /*
      we save the number of non-zero variables in bad constraint has.
   */
   int* listnconsvars;  //example {2,2,2,3,3,3}
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&listnconsvars,nSlotConss));
   
   /*to not allocate buffer array over and over again, we create one, with
   size = maxnconsvars. and then we intialize it with the first few variables from vars. 
   */
   SCIP_CALL(SCIPallocBufferArray(relaxscip, varbuffers, maxnconsvars));
   for (int v = 0; v < maxnconsvars; v++)
   {
      (*varbuffers)[v] =vars[v];
   }

   fprintf(prob,"all = %d\n",allnconsvars);
   
   counter=0;
   for (int r = 0; r < nSlotConss; ++r)
   {
      nconsvars=0;
      id = (*badconss)[r];
      SCIP_CONS* cons = conss[id];

      // printf("%s \t",SCIPconsGetName(cons));
      SCIP_CALL(SCIPgetConsNVars(relaxscip, cons, &nconsvars, &success)); 
      SCIP_CALL(SCIPgetConsVars(relaxscip, cons, (*varbuffers), nconsvars, &success));
      if (!success){
      abort(); }
      listnconsvars[r] = nconsvars;
      fprintf(prob," %d ",listnconsvars[r]);
      for (int j = 0; j < nconsvars; ++j)                                            /* (8) */
      {
         int varbufindex = SCIPvarGetIndex((*varbuffers)[j])-SCIPvarGetIndex(vars[0]);
         assert(varbufindex != NULL);
         listconsvarids[counter]=varbufindex;
         fprintf(prob,"%s ",SCIPvarGetName((*varbuffers)[j]));
         
         counter++;
      }
   
   }
   
   int* increasingorder; //example {2,4,6,9,12,...}
   SCIP_CALL(SCIPallocBufferArray(relaxscip,&increasingorder,nSlotConss));
   increasingorder[0] = listnconsvars[0]; //listnconsvars[0];
   fprintf(prob,"\n Increasing order :\n");
   for(int r=1; r<nSlotConss;r++)
   {
      increasingorder[r]=listnconsvars[r]+increasingorder[r-1];
   }
   fprintf(prob,"\n");
   //printing to prob.txt
   for(int r=0; r<nSlotConss;r++)
   {
      fprintf(prob," %d ",increasingorder[r]);
   }

   for(int r=0; r<nSlotConss;r++)
   {
      for (int p = increasingorder[r]-listnconsvars[r]; p < increasingorder[r]; p++)
      {
         // fprintf(prob,"%s ",SCIPvarGetName(vars[listconsvarids[p]]));
         fprintf(prob,"%s ",SCIPvarGetName(vars[listconsvarids[p]]));
         fprintf(prob,"%d ",listconsvarids[p]);
      }
      fprintf(prob,"\n");
   }


   fclose(prob);

   SCIP_CALL(SCIPallocMemory(relaxscip,probdata));
   (*probdata)->nSlotConss = nSlotConss;
   (*probdata)->allnconsvars= allnconsvars;  //sum of all nconsvars;
   (*probdata)->listnconsvars = listnconsvars;
   (*probdata)->listconsvarids = listconsvarids;
   (*probdata)->increasingorder = increasingorder;
   (*probdata)->arrangedgoodconss = arrangedgoodconss;
   (*probdata)->storenconsvars = storenconsvars;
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
            SCIP_Real* compare;
            SCIP_CALL(SCIPallocBufferArray(scip, &compare, nconsvars));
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
   return SCIP_OKAY;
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
         
         // const char * consvarname = SCIPvarGetName(consvar);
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
      if( solvals[v] == 1 && solvals[v+1] == 1)
      {
         solvals[v] = 0;   
      }
      secondsolvals[v]=solvals[v];
      //prinf("(%s,%f,%f)\n",SCIPvarGetName(var), secondsolvals[v],SCIPgetVarSol(lagrscip,var));
     
      
   }

   /*to get a better upperbound*/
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
SCIP_RETCODE SCIPgetFeasUpperbound(
   SCIP* scip,   
   SCIP_VARDATA** vardata,
   SCIP_VAR*** VARSinsidegoodconss,
   int** feasol,
   int nSlotConss,
   int* increasingorder,
   int* listnconsvars,
   int* listconsvarids,
   int* arrangedgoodconss,
   FILE** fromprob,
   SCIP_Real* weights,
   SCIP_Real* objVal,                               //final objective value in original problem, when multiplied with the original weight. 
   SCIP_SOL** mysol
   )
{
   SCIP_Bool valid;
   SCIP_VAR** vars=SCIPgetVars(scip);
   int nvars = SCIPgetNVars(scip);
   int nconsvars = 0;
   int nconss = SCIPgetNConss(scip);

   for(int r = 0; r<nconss-nSlotConss;r++)
   {
      int id = arrangedgoodconss[r];
      SCIP_CONS* cons = SCIPgetConss(scip)[id];  
      // fprintf((*fromprob),"\n %s, %d\n",SCIPconsGetName(cons), id);
      if(SCIPconsGetLhs(scip,cons,&valid)==1)
      {

         SCIP_CALL(SCIPgetConsNVars(scip, cons, &nconsvars, &valid));
         SCIP_CALL(SCIPgetConsVars(scip, cons, (*VARSinsidegoodconss), nconsvars, &valid));
         if (!valid){abort(); }
         for (int j = 0; j < nconsvars; ++j)                                            /* (8) */
         {
            SCIP_VAR* varx = ((*VARSinsidegoodconss))[j];
            *vardata=SCIPvarGetData(varx);
            // fprintf((*fromprob),"%s\t",SCIPvarGetName(varx));
            int varbufindex = SCIPvardatagetVarindex(*vardata);  //get the index, which will be used in assigning values to the feassol.
            assert(varbufindex != NULL);
            // fprintf((*fromprob),"varbufindex %d\t",varbufindex);  

            if ((*feasol)[varbufindex]!=0)         //if it is -1 or 2 or another thing, depending on what we assigned for it. 
            {
               
               // (*feasol)[varbufindex]=1;
               *vardata=SCIPvarGetData(varx);

               int* varids = SCIPvardataGetconsscontainingvar(*vardata); 
               assert(varids=!NULL);
               int nbadconssVarisin = SCIPvardataGetnbadconssVarisin(*vardata);
               // fprintf((*fromprob),"nvarincons = %d\t",nbadconssVarisin);

               if(nbadconssVarisin<=1)   //if the variable isnot constrained by any capacity, it will become 1. 
               {
                  (*feasol)[varbufindex]=1;
               }

               else
               {         
                  for(int t=0;t<nbadconssVarisin;t++)
                  {
            
                     // fprintf((*fromprob),"(sid=%d, order=%d, nconsvars=%d,%d) \t",varids[t],increasingorder[varids[t]],listnconsvars[varids[t]],increasingorder[increasingorder[varids[t]]]);
                     
                     // varids[t] gives the constraint address. There we still would like to find out which variables are found.
                     for(int p=increasingorder[varids[t]]-listnconsvars[varids[t]]; p<increasingorder[varids[t]]; ++p)
                     {

                        if(SCIPvarGetIndex(vars[listconsvarids[p]])-SCIPvarGetIndex(vars[0])!=varbufindex)//making sure we are not working on the same variable
                        {
                           // fprintf((*fromprob),"var = %s\t",SCIPvarGetName(vars[listconsvarids[p]]));
                           if((*feasol)[listconsvarids[p]]==-1)
                           {
                              (*feasol)[listconsvarids[p]]=0;
                              
                           }
                           else if((*feasol)[listconsvarids[p]]==2)
                           {
                              if(weights[listconsvarids[p]]>=weights[varbufindex])
                              {
                                 (*feasol)[listconsvarids[p]]=0;
                                 
                              }
                              else
                              {
                                 (*feasol)[varbufindex]=0;
                              }
                           }
                           else
                           {
                              (*feasol)[varbufindex]=1;
                              continue;
                           }
                        }
                     }
                     // fprintf((*fromprob),"\n");
                  }  
               }
               if((*feasol)[varbufindex]==0)
               {
                  continue;
               }
               else
               {      
                  for(int s=0; s<nconsvars;++s)
                  {
                     if(s!=j)
                     {
                     
                        SCIP_VAR* varnext = ((*VARSinsidegoodconss))[s];
                        *vardata = SCIPvarGetData(varnext);
                        int varnextindex = SCIPvardatagetVarindex(*vardata);
                        // fprintf((*fromprob),"nextvarindex %d \t",varnextindex);
                        (*feasol)[varnextindex]=0;
                     }
                  }
               }
            }
                  
            // fprintf((*fromprob),"(%s,%d,%d)\n",SCIPvarGetName(varx), varbufindex,(*feasol)[varbufindex]);
         }
         // fprintf((*fromprob),"\n");
      }  
   }

   /*now we save this solution to the solution array given*/

   SCIP_Real upper = 0;
   SCIP_CALL( SCIPcreateSol(scip, mysol, NULL) );

   for(int v=0;v<nvars;v++)
   {
      if((*feasol)[v]==-1||(*feasol)[v]==2){(*feasol)[v]=1;}
      upper += weights[v]*((*feasol)[v]);
      
      // fprintf((*fromprob)," (%s %d weight %f) \n ", SCIPvarGetName(vars[v]),(*feasol)[v], weights[v]);
      SCIPsetSolVal(scip,(*mysol),vars[v],(*feasol)[v]);
   }
   printf("compare: previous %f, current %f",  (*objVal), upper);
   if(upper < (*objVal))
   {
      ( *objVal)=upper;
      fprintf((*fromprob),"objval  in original value will be: %f", (*objVal));

      SCIP_CALL( SCIPtrySol(scip,(*mysol),TRUE,TRUE, TRUE,TRUE, TRUE,&valid));
      // SCIP_CALL( SCIPtrySolFree(scip, mysol, TRUE, FALSE, FALSE, FALSE, FALSE, &valid) );
      SCIP_CALL(SCIPprintSol(scip,(*mysol),*fromprob,TRUE));
      if( valid )
      {
         SCIP_CALL( SCIPsetObjlimit(scip, (*objVal)));  
         printf("this heuristic found a solutions \n");
         // SCIP_CALL( SCIPmarkRelaxSolValid(scip, relax, TRUE) );
      }
      else
      {
         /* free solution structure, since SCIPtranslateSubSol would recreate in the next round */
         printf("didn't work");
         SCIP_CALL( SCIPfreeSol(scip, mysol ));
         assert(mysol == NULL);
      }
   }
   else{printf("not better upperbound");SCIP_CALL( SCIPtrySol(scip,(*mysol),TRUE,TRUE, TRUE,TRUE, TRUE,&valid));}
   return SCIP_OKAY;
}

SCIP_RETCODE scipgetsolutions(SCIP* scip, SCIP_VAR** vars, SCIP_Real** solvals, SCIP_Real* relaxval, SCIP_Real* dualmultipliers, SCIP_Real sumofduals,SCIP_SOL** bestsol)
{
   double sum;
   FILE* varobj;
   varobj=fopen("varobj.txt","wr");
   FILE* problemstate;
   problemstate = fopen("problemstate.txt","w+"); 
   FILE* solutions;
   solutions = fopen("solutions2.txt","w+");

   SCIP_VARDATA* vardata;

   int nvars = SCIPgetNVars(scip);
   for(int v=0;v<nvars;v++)
   {
      SCIP_VAR* var = vars[v];
      sum =SCIPvarGetObj(var);
      
      vardata=SCIPvarGetData(var);
      int* varids = SCIPvardataGetconsscontainingvar(vardata); 
      int nbadconssVarisin = SCIPvardataGetnbadconssVarisin(vardata);

      for(int t=0;t<nbadconssVarisin;t++)
      {
         sum += dualmultipliers[varids[t]];
         // fprintf(varobj,"{%d, %f, %f\t",varids[t], dualmultipliers[varids[t]],sum);
      }

      
      // findmin += sum*solvals[v];
      // fprintf(varobj, "solval %f, coefficient %f, sum %f", solvals[v],sum, findmin);
      // fprintf(varobj,"}\n\n");
      SCIP_CALL(SCIPaddVarObj(scip,var,sum));
      // add = weights[v]+sum;
      
   }
      
   // SCIPinfoMessage(scip, TimeCollector, "\n finished changing the variable's weight after (sec) : %f\n", SCIPgetClockTime(scip, varslottime));
   
   SCIP_CALL(SCIPaddOrigObjoffset(scip,-1*sumofduals));
   // SCIP_CALL(SCIPprintOrigProblem(scip, problemstate, "lp", FALSE));
   SCIPsetMessagehdlrQuiet(scip, TRUE);
   // fclose(AfterPreProcessing);

   SCIP_CALL( SCIPtransformProb(scip) );
   SCIP_CALL( SCIPsolve(scip) );
   *relaxval = SCIPgetPrimalbound(scip);
   SCIPdebugMessage("relaxation bound = %e status = %d\n", *relaxval, SCIPgetStatus(scip));
   /*get the best solution*/   
   *bestsol = SCIPgetBestSol(scip) ;
   SCIP_CALL(SCIPallocBufferArray(scip,solvals,nvars+1)); 

   /*text output*/
   // fprintf(solutions,"first iteration \t bound=%f, \t objsol=%f \n",SCIPgetPrimalbound(scip),*relaxval);
   SCIP_CALL(SCIPprintBestSol(scip,solutions,FALSE));

   /*store the solution in solvals so we can later export it to subgradient function*/
   SCIPgetSolVals(scip,*bestsol,nvars,vars,*solvals);
   fclose(varobj);
   fclose(solutions);
   fclose(problemstate);

   return SCIP_OKAY;
}

SCIP_Real getnorm(SCIP_Real* array, int sizeofarray)
{
   SCIP_Real norm = 0;
   for(int r=0; r<sizeofarray;++r)
   {
      norm += array[r]*array[r];
   }
   norm=sqrt(norm);
   return norm;   
}