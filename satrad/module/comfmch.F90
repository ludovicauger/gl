MODULE   COMFMCH
#include "tsmbkind.h" 

! Brett Harris (Jun 97)
! Rose Munro (July 97) Changed to accomodate multiple satellite series and 
! subtype
       USE PARAM_1DVAR, ONLY :JPTSERIES_USED,JPTSATID_USED,&
       JPTCHAN_USED,JPTSUBTYPE_USED

      INTEGER_M ::&                                  
        NFMCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED),&
        KFMCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,&  
        JPTCHAN_USED)                                        

END MODULE COMFMCH
