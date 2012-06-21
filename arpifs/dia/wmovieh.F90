SUBROUTINE WMOVIEH

!**** *WMOVIEH* -

!     Purpose.
!     --------
!        Write Header of movies file

!**   Interface.
!     ----------
!        *CALL* *WMOVIEH


!     Method.
!     -------
!        See documentation


!     Author.
!     -------
!        Pascal Lamboley *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-10-08
!        Modified : 97-08-06 P. Lamboley : Harpe format 4.2
!        Modified : 98-03-13 VALPARAISO
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGUNG   ,NDGUXG   ,&
            &NDLUNG   ,NDLUXG   ,NFLEVG   ,NSMAX    ,&
            &NDGSAG   ,NDGENG
USE YOMCT0   , ONLY : LELAM
USE YOMOP    , ONLY : NCADFORM
USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET
USE YOMLEG   , ONLY : RLATIG
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YEMGEO   , ONLY : ERPK     ,EDELX   ,EDELY  ,&
            &ELONC    ,ELATC    ,ELON1    ,ELAT1    ,ELON2    ,&
            &ELAT2    ,ELON0    ,ELAT0    ,LMAP
USE YOMCST   , ONLY : RA


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISHELL


CHARACTER CLCOMM*30, CLMOD*4, CLSHELL*37

!     LOCAL INTEGER SCALARS
INTEGER_M :: IC, IDEB, IFIN, IUSED, IVERS



Write (NulOut,*) 'WMOVIEH : Writing header, unit=',npppsh

IF (.NOT.LELAM) THEN
  CLMOD='ARP '
  IUSED=1
  IVERS=42
  CALL WRIMOVA(IVERS, CLMOD, IUSED,NINDAT,NSSSSS,NSTTYP,RSTRET,&
   &RLOCEN,RMUCEN,NDLON,NDGLG,NSMAX,NFLEVG,&
   &RLATIG,NLOENG,NDGSAG,NDGENG,NpppSh)
ELSE
  IF(NCADFORM == 0) THEN
    CLMOD='ALA '
  ELSE
    CLMOD='AL1 '
  ENDIF
  IUSED=0
  IVERS=42
  IDEB=NDLUXG-NDLUNG+1
  IFIN=NDGUXG-NDGUNG+1

  CALL EWRIMOVA(IVERS, CLMOD, IUSED,NINDAT,NSSSSS,NSTTYP,&
   &NSMAX,NFLEVG,IDEB,IFIN,LMAP,&
   &ERPK,ELON0,ELAT0,ELONC,ELATC,EDELX,EDELY,&
   &ELON1,ELAT1,ELON2,ELAT2,RA,NpppSh)

ENDIF

RETURN
END SUBROUTINE WMOVIEH


