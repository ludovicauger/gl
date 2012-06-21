MODULE   COMTBER
#include "tsmbkind.h" 

! Brett Harris (Jun 97)
! Rose Munro (July 97) Changed to include satellite series, id and sub-type
       USE PARAM_1DVAR, ONLY :  JPTSERIES_USED,JPTSATID_USED,&
       JPTSUBTYPE_USED,JPTTYPS,JPTCHAN     

      REAL_B    :: RMTBERR(JPTSERIES_USED,JPTSATID_USED,&             !COMTBER
                 JPTSUBTYPE_USED,JPTTYPS,JPTCHAN)
END MODULE COMTBER
     

