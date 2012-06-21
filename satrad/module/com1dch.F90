  MODULE   COM1DCH
#include "tsmbkind.h" 

! Brett Harris (Jun 97)
! Rose Munro  (July 97) Changed to include multiple satellite series, 
! id and subtype 

       USE PARAM_1DVAR, ONLY :  JPTSERIES_USED,JPTSATID_USED,&
        JPTSUBTYPE_USED,JPTTYPS,JPTCHAN_USED                                                   
      INTEGER_M :: &                                                   
      N1DCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,JPTTYPS),&
      K1DCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,JPTTYPS,&
      JPTCHAN_USED)

  END MODULE COM1DCH
