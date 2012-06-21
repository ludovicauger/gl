SUBROUTINE READVEC (cdfile,pritz,pbltop)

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
!                     pbltop  -- optional argument. Height of boundary layer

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
!        Modified : 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 00-10-26 by M.Fisher : added optional argument PBLTOP

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMMSC   , ONLY : NINTLEN
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NUMP
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYLEVS   ,NPSP
USE YOMMPI   , ONLY : MINTET
USE YOMLAP   , ONLY : NASM0    ,MYMS
USE YOMTAG   , ONLY : MTAGREADVEC
USE YOMGRB   , ONLY : NGRBVO   ,NGRBD    ,NGRBT    ,NGRBQ    ,&
                    & NGRBO3   ,NGRBLNSP ,NGRBBLH
USE YOMSKF   , ONLY : LSKF
USE YOMGEM   , ONLY : NGPTOT
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS
USE YOM_YGFL , ONLY : YO3


IMPLICIT NONE

CHARACTER*(*) cdfile
REAL_B, INTENT(OUT), OPTIONAL :: pritz, pbltop(NGPTOT)


END SUBROUTINE READVEC
