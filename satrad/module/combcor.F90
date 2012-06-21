MODULE   COMBCOR
#include "tsmbkind.h" 

! Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series, id's
! and subtypes

       USE PARAM_1DVAR, ONLY :  JPTSERIES_USED,JPTSATID_USED,&
         JPTSUBTYPE_USED,JPTTYPS,JPTCHAN_USED,JPTCHAN,JPRED

      INTEGER_M :: NX(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED)
      REAL_B    :: BCCOEF(JPTCHAN,JPRED,JPTSERIES_USED,&
                 JPTSATID_USED,JPTSUBTYPE_USED)

END MODULE COMBCOR






