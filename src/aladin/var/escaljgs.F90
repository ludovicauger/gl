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
!        B.Chapnik: 10-Mar-06 Phasing w/ CY30R2 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NMSMAX
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMSPJB  , ONLY : SPJB
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : MVALUE
USE YOMJG    , ONLY : FGSCNM3D, FGSCNM2D, N_SPJB_VARS ,SPJB_VARS_INFO
USE YOMMP    , ONLY : MYLEVS   ,NPSP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IKSTAR, ILEVO, IM, IN, JLEV, JSP, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

#include "fkstar.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESCALJGS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (NCNTVAR == 1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

  DO JFIELD=1,N_SPJB_VARS
    IPTJB = SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF(NPSP == 1)THEN
        DO JSP=1,NSPEC2
          IN=NVALUE(JSP)
          IM=MVALUE(JSP)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          SPJB%SP2D(JSP,IPTJB) = &
            & FGSCNM2D(IKSTAR,IPTJB)*SPJB%SP2D(JSP,IPTJB)**2
        ENDDO
      ENDIF
    ELSE
      DO JSP=1,NSPEC2
        IN=NVALUE(JSP)
        IM=MVALUE(JSP)
        IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
        DO JLEV=1,NFLEVL
          ILEVO=MYLEVS(JLEV)
          SPJB%SP3D(JLEV,JSP,IPTJB) = &
            & FGSCNM3D(ILEVO,IKSTAR,IPTJB)*SPJB%SP3D(JLEV,JSP,IPTJB)**2
        ENDDO
      ENDDO
    ENDIF
  ENDDO
!    -------------------------------------------------------------

ELSEIF (NCNTVAR == 2) THEN

!*       2.    CONTROL VARIABLES ARE NORMALIZED DEPARTURES OF MODEL
!              VARIABLES FROM BACKGROUND FIELD
!              ----------------------------------------------------

  DO JSP=1,NSPEC2
    SPJB%SP3D(:,JSP,:) = 1.0_JPRB
  ENDDO

  DO JSP=1,NSPEC2
    SPJB%SP2D(JSP,:) = 1.0_JPRB
  ENDDO

!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN ESCALJGS: ERRONEOUS CHOICE OF'',&
   & '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR  
  CALL ABOR1('ESCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESCALJGS',1,ZHOOK_HANDLE)
END SUBROUTINE ESCALJGS
