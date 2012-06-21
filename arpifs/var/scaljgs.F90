SUBROUTINE SCALJGS

!**** *SCALJGS*  - DEFINE INNER PRODUCT FOR JG IN SPECTRAL SPACE

!     Purpose.
!     --------
!     DEFINE THE INNER PRODUCT FOR THE MINIMIZATION

!**   Interface.
!     ----------
!        *CALL* *SCALJGS

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley           *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-02-01
!        BILL HECKLEY  3/06/91  - VERTICAL CORRELATIONS
!        BILL HECKLEY  21/02/92 - Vertical coupling now done in terms
!                                 of eigenvectors.
!        LARS ISAKSEN  06/06/95 - Reordering of spectral arrays
!        MODIFIED M. Hamrud  95-12-15 remove NCNTVAR=3,NFGM .ne. 1,cleaning
!        LARS ISAKSEN  05/05/96 - Adapted for Message Passing
!        Mike Fisher   01/08/96 - Remove RLAPIN from the inner product
!        Elias Holm    15/12/97 - Ozone included
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMSPJB  , ONLY : SPVORJB  ,SPDIVJB  ,SPTJB    ,SPQJB    ,SPO3JB   ,SPSPJB
USE YOMLAP   , ONLY : NASM0    ,NVALUE   ,MYMS
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS   ,NPSP
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

REAL(KIND=JPRB) :: ZMFACTA(NSPEC2)

INTEGER(KIND=JPIM) :: ILEVO, IM, IN, JLEV, JMLOC, JSP

REAL(KIND=JPRB) :: ZMFACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!    -------------------------------------------------------------

!       0. DEFINE HELP ARRAY 
!          -----------------

IF (LHOOK) CALL DR_HOOK('SCALJGS',0,ZHOOK_HANDLE)
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  IF (IM==0) THEN
    ZMFACT=1.0_JPRB
  ELSE
    ZMFACT=2.0_JPRB
  ENDIF
  ZMFACTA(NASM0(IM):NASM0(IM)+2*(NSMAX+1-IM)-1)=ZMFACT
ENDDO

IF (NCNTVAR == 1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

!*      1.1   VORTICITY FIELD
!              ---------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPVORJB(JLEV,JSP) = FGSCNM%VOR(ILEVO,IN)*SPVORJB(JLEV,JSP)**2*ZMFACTA(JSP)
    ENDDO
  ENDDO

!*       1.2   DIVERGENCE FIELD
!              ----------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPDIVJB(JLEV,JSP) = FGSCNM%DIV(ILEVO,IN)*SPDIVJB(JLEV,JSP)**2*ZMFACTA(JSP)
    ENDDO
  ENDDO

!*       1.3   Mass field P
!              ------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPTJB(JLEV,JSP)= FGSCNM%TU(ILEVO,IN)*SPTJB(JLEV,JSP)**2*ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      1.4    SPECIFIC HUMIDITY FIELD
!              -----------------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPQJB(JLEV,JSP)= FGSCNM%Q(ILEVO,IN)*SPQJB(JLEV,JSP)**2*ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      1.5    OZONE FIELD
!              -----------

  IF(YO3%LSPJB) THEN
    DO JSP=1,NSPEC2
      IN=NVALUE(JSP)
      DO JLEV=1,NFLEVL
        ILEVO=MYLEVS(JLEV)
        SPO3JB(JLEV,JSP)= FGSCNM%O3(ILEVO,IN)*SPO3JB(JLEV,JSP)**2*ZMFACTA(JSP)
      ENDDO
    ENDDO
  ENDIF

!*      1.6   SURFACE PRESSURE FIELD
!              ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      IN=NVALUE(JSP)
      SPSPJB(JSP) = FGSCNM%PSU(IN)*SPSPJB(JSP)**2*ZMFACTA(JSP)
    ENDDO
  ENDIF

!    -------------------------------------------------------------

ELSEIF (NCNTVAR == 2) THEN

!*       2.    CONTROL VARIABLES ARE NORMALIZED DEPARTURES OF MODEL
!              VARIABLES FROM BACKGROUND FIELD
!              ----------------------------------------------------

!*      2.1   VORTICITY FIELD
!             ---------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPVORJB(JLEV,JSP) = ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      2.2   DIVERGENCE FIELD
!             ----------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPDIVJB(JLEV,JSP) = ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      2.3   Mass field P
!             ------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPTJB(JLEV,JSP) = ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      2.4   SPECIFIC HUMIDITY FIELD
!             -----------------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPQJB(JLEV,JSP) = ZMFACTA(JSP)
    ENDDO
  ENDDO

!*      2.5    OZONE FIELD
!              -----------

  IF(YO3%LSPJB)THEN
    DO JSP=1,NSPEC2
      DO JLEV=1,NFLEVL
        SPO3JB(JLEV,JSP) = ZMFACTA(JSP)
      ENDDO
    ENDDO
  ENDIF

!*      2.6   SURFACE PRESSURE FIELD
!             ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      SPSPJB(JSP) = ZMFACTA(JSP)
    ENDDO
  ENDIF

!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN SCALJGS: ERRONEOUS CHOICE OF'',&
   & '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR  
  CALL ABOR1('SCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SCALJGS',1,ZHOOK_HANDLE)
END SUBROUTINE SCALJGS
