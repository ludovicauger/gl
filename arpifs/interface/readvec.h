SUBROUTINE READVEC (cdfile,pritz)

!*** *READVEC*

!   Purpose.
!   --------
!      To read a GRIB-format vector into SPA3 and SPA2

!   Interface.
!   ----------

!      CALL READVEC (CDFILE)

!   Explicit Inputs:
!                     cdfile  -- name of file containing the vector
!   Explicit Output:
!                     pritz   -- optional argument. Used to return the
!                                ritz value of a singular vector

!   Externals.
!   ----------

!   Reference.
!   ----------

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original 21/11/95
!      29/01/97 -- message passing

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2G  ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS
USE YOMMPI   , ONLY : MINTET
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMTAG   , ONLY : MTAGREADVEC
USE YOMGRB   , ONLY : NGRBVO   ,NGRBD    ,NGRBT    ,NGRBQ    ,NGRBLNSP


IMPLICIT NONE

CHARACTER*(*) cdfile
REAL_B, INTENT(OUT), OPTIONAL :: pritz


END SUBROUTINE READVEC
