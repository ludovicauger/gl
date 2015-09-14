SUBROUTINE SCALJGS(YDGEOMETRY,YD_JB_STRUCT)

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
!      Bill Heckley           *ECMWF*   91-02-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMLAP   , ONLY : YRLAP
USE YOMJG    , ONLY : TYPE_JB_STRUCT

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

REAL(KIND=JPRB) :: ZMFACTA(YDGEOMETRY%YRDIM%NSPEC2)

INTEGER(KIND=JPIM) :: ILEVO, IM, IN, JLEV, JMLOC, JSP, JFIELD, IPTJB

REAL(KIND=JPRB) :: ZMFACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!    -------------------------------------------------------------

!       0. DEFINE HELP ARRAY 
!          -----------------

IF (LHOOK) CALL DR_HOOK('SCALJGS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, NVALUE=>YRLAP%NVALUE, &
 & MYLEVS=>YDMP%MYLEVS, NPSP=>YDMP%NPSP)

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


  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF(NPSP == 1)THEN
        DO JSP=1,NSPEC2
          IN=NVALUE(JSP)
          YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,IPTJB) = &
                      & YD_JB_STRUCT%JB_DATA%FGSCNM2D(IN,IPTJB)* &
                      & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,IPTJB)**2*ZMFACTA(JSP)
        ENDDO
      ENDIF
    ELSE
      DO JSP=1,NSPEC2
        IN=NVALUE(JSP)
        DO JLEV=1,NFLEVL
          ILEVO=MYLEVS(JLEV)
          YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JLEV,JSP,IPTJB) = &
               & YD_JB_STRUCT%JB_DATA%FGSCNM3D(ILEVO,IN,IPTJB)* &
               & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JLEV,JSP,IPTJB)**2*ZMFACTA(JSP)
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
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,JSP,:) = ZMFACTA(JSP)
  ENDDO

  IF(NPSP == 1)THEN
    DO JSP=1,NSPEC2
      YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,:) = ZMFACTA(JSP)
    ENDDO
  ENDIF
  
!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN SCALJGS: ERRONEOUS CHOICE OF'',&
   & '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR  
  CALL ABOR1('SCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SCALJGS',1,ZHOOK_HANDLE)
END SUBROUTINE SCALJGS
