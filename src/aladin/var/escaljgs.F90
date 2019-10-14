SUBROUTINE ESCALJGS(YDGEOMETRY,YD_JB_STRUCT)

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
!      Samir Issara  *CNRM/GMAP/EXT* (based on scaljgs)
!      Original : 97-05-05

!     Modifications.
!     --------------
!      Modified : 01-03-16 C. Fischer fgscnm now a f90 structure
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      B.Chapnik: 10-Mar-06 Phasing w/ CY30R2 
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A.Ambar: Mar-2018 (CY46), Adaptation with calling routine changes (suescal.F90)
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NCNTVAR
USE YOMJG    , ONLY : TYPE_JB_STRUCT  ! JB_DATA%SPJB, FGSCNM3D, FGSCNM2D, N_SPJB_VARS ,SPJB_VARS_INFO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT
INTEGER(KIND=JPIM) :: IKSTAR, ILEVO, IM, IN, JLEV, JSP, JFIELD, IPTJB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESCALJGS',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & NPSP=>YDGEOMETRY%YRMP%NPSP, MYLEVS=>YDGEOMETRY%YRMP%MYLEVS)
!     ------------------------------------------------------------------

IF (NCNTVAR == 1) THEN

!*      1.    CONTROL VARIABLES ARE MODEL VARIABLES
!              -------------------------------------

  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF(NPSP == 1)THEN
        DO JSP=1,NSPEC2
          IN=YDGEOMETRY%YRLAP%NVALUE(JSP)
          IM=YDGEOMETRY%YRELAP%MVALUE(JSP)
          IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
          YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,IPTJB) = &
            & YD_JB_STRUCT%JB_DATA%FGSCNM2D(IKSTAR,IPTJB)* &
            & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,IPTJB)**2
        ENDDO
      ENDIF
    ELSE
      DO JSP=1,NSPEC2
        IN=YDGEOMETRY%YRLAP%NVALUE(JSP)
        IM=YDGEOMETRY%YRELAP%MVALUE(JSP)
        IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
        DO JLEV=1,NFLEVL
          ILEVO=MYLEVS(JLEV)
          YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JLEV,JSP,IPTJB) = &
            & YD_JB_STRUCT%JB_DATA%FGSCNM3D(ILEVO,IKSTAR,IPTJB)* &
            & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JLEV,JSP,IPTJB)**2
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
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,JSP,:) = 1.0_JPRB
  ENDDO

  DO JSP=1,NSPEC2
    YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JSP,:) = 1.0_JPRB
  ENDDO

!    -------------------------------------------------------------

ELSE

  WRITE (NULERR,'('' ERROR IN ESCALJGS: ERRONEOUS CHOICE OF'',&
   & '' CONTROL VARIABLE. NCNTVAR ='',I5)') NCNTVAR  
  CALL ABOR1('ESCALJGS: ABOR1 CALLED')

ENDIF

!    -------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESCALJGS',1,ZHOOK_HANDLE)
END SUBROUTINE ESCALJGS
