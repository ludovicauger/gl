SUBROUTINE ESCALJGS

!**** *ESCALJGS*  - DEFINE INNER PRODUCT FOR JG IN SPECTRAL SPACE
!                              FOR ALADIN

!     Purpose.
!     --------
!     DEFINE THE INNER PRODUCT FOR THE MINIMIZATION

!**   Interface.
!     ----------
!        *CALL* *ESCALJGS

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
!        Samir Issara  *CNRM/GMAP/EXT* (based on scaljgs)

!     Modifications.
!     --------------
!        Original : 97-05-05
!        Modified : 97-11-10 A. Horanyi adapted to the new environment
!        Modified : 99-11-05 C. Fischer phase with CY21T2_r5
!        Modified : 01-03-16 C. Fischer fgscnm now a f90 structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NMSMAX
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMSPJB  , ONLY : SPVORJB  ,SPDIVJB  ,SPTJB    ,SPQJB    ,SPSPJB
USE YOMLAP   , ONLY :     NVALUE   
USE YEMLAP   , ONLY : MVALUE
USE YOMJG    , ONLY : FGSCNM
USE YOMMP    , ONLY : MYLEVS   ,NPSP

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IKSTAR, ILEVO, IM, IN, JLEV, JSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

#include "fkstar.h"

!    -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESCALJGS',0,ZHOOK_HANDLE)
IF (NCNTVAR == 1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

!*      1.1   VORTICITY FIELD
!              ---------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPVORJB(JLEV,JSP) = FGSCNM%VOR(ILEVO,IKSTAR)*SPVORJB(JLEV,JSP)**2
    ENDDO
  ENDDO

!*       1.2   DIVERGENCE FIELD
!              ----------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPDIVJB(JLEV,JSP) = FGSCNM%DIV(ILEVO,IKSTAR)*SPDIVJB(JLEV,JSP)**2
    ENDDO
  ENDDO

!*       1.3   Mass field P
!              ------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPTJB(JLEV,JSP)= FGSCNM%TU(ILEVO,IKSTAR)*SPTJB(JLEV,JSP)**2
    ENDDO
  ENDDO

!*      1.4   SPECIFIC HUMIDITY FIELD
!              -----------------------

  DO JSP=1,NSPEC2
    IN=NVALUE(JSP)
    IM=MVALUE(JSP)
    IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
    DO JLEV=1,NFLEVL
      ILEVO=MYLEVS(JLEV)
      SPQJB(JLEV,JSP)= FGSCNM%Q(ILEVO,IKSTAR)*SPQJB(JLEV,JSP)**2
    ENDDO
  ENDDO

!*      1.5   SURFACE PRESSURE FIELD
!              ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      IN=NVALUE(JSP)
      IM=MVALUE(JSP)
      IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
      SPSPJB(JSP) = FGSCNM%PSU(IKSTAR)*SPSPJB(JSP)**2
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
      SPVORJB(JLEV,JSP) = 1.0_JPRB
    ENDDO
  ENDDO

!*      2.2   DIVERGENCE FIELD
!             ----------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPDIVJB(JLEV,JSP) = 1.0_JPRB
    ENDDO
  ENDDO

!*      2.3   Mass field P
!             ------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPTJB(JLEV,JSP) = 1.0_JPRB
    ENDDO
  ENDDO

!*      2.4   SPECIFIC HUMIDITY FIELD
!             -----------------------

  DO JSP=1,NSPEC2
    DO JLEV=1,NFLEVL
      SPQJB(JLEV,JSP) = 1.0_JPRB
    ENDDO
  ENDDO

!*      2.5   SURFACE PRESSURE FIELD
!             ----------------------

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      SPSPJB(JSP) = 1.0_JPRB
    ENDDO
  ENDIF

!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN ESCALJGS: ERRONEOUS CHOICE OF'',&
   & '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR  
  CALL ABOR1('ESCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESCALJGS',1,ZHOOK_HANDLE)
END SUBROUTINE ESCALJGS
