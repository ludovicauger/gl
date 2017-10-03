!OCL  NOEVAL
SUBROUTINE GNHQE_GRP(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,KST,KEND,&
 & PRT,PRTL,PRTM,PREL,PREM,PXYB,PXYBDER,&
 & PQCHAL,PQCHAM,PDEL_QCHAF,PEQCHAF,&
 & PHIHL,PHIHM,PHIFL,PHIFM,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PSGRTL,PSGRTM)

!**** *GNHQE_GRP* - Computation of the pressure gradient force term used in the
!                   RHS of the horizontal wind equation in the NHQE model.
!                   This term is computed at full levels.

!     Purpose.
!     --------
!     Computation of the pressure gradient force term, in the NHQE model.
!     Expression is: exp((R/Cp) Qcha) ( GRP_HYD + GRP_ADD )
!     where:
!      * GRP_HYD looks like the hydrostatic part of the pressure gradient force term
!        but some NH effects are hidden in the modified temperature Tt.
!        GRP_HYD = grad(Phi) + R Tt grad(prehyd)/prehyd
!        This term is treated as closely as in the hydrostatic model.
!      * GRP_ADD is an additional contribution containing some NH effects.
!        GRP_ADD = dQcha/d(log(prehyd)) grad(Phi) + R Tt Qcha
!     This routine uses a modified temperature Tt = T exp(-(R/Cp) Qcha).

!**   Interface.
!     ----------
!        *CALL* *GNHQE_GRP(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           YDGEOMETRY  : structure containing geometry
!           KST         : start of work
!           KEND        : working length
!           PRT         : "R Tt" at full levels
!           PRTL        : zonal component of "grad (R Tt)" at full levels
!           PRTM        : meridian component of "grad (R Tt)" at full levels
!           PREL        : zonal component of "grad (prehyds)"
!           PREM        : meridian component of "grad (prehyds)"
!           PXYB        : contains pressure depth, "delta", "alpha".
!           PXYBDER     : contains grad(delta), grad(alpha), grad(alpha + log prehyd)
!           PQCHAL      : zonal comp of "grad (log(pre/prehyd))" at full levels
!           PQCHAM      : merid comp of "grad (log(pre/prehyd))" at full levels
!           PDEL_QCHAF  : [Delta Qcha] at full levels
!           PEQCHAF     : exp((R/Cp) Qcha) at full levels
!           PHIHL       : zonal component of "grad[Phi]" at half levels (LVERTFE=F only)
!           PHIHM       : merid component of "grad[Phi]" at half levels (LVERTFE=F only)
!           PHIFL       : zonal component of "grad[Phi]" at full levels
!           PHIFM       : merid component of "grad[Phi]" at full levels

!         * OUTPUT:
!           PSGRTL      : zonal comp. of pressure gradient force
!           PSGRTM      : merid comp. of pressure gradient force

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      K. Yessad (METEO-FRANCE/CNRM/GMAP), after GPGRP.
!      Original : March 2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE
USE INTDYN_MOD   , ONLY : YYTXYB, YYTXYBDER

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYB(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXYBDER(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTXYBDER%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCHAM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEL_QCHAF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEQCHAF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIFM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSGRTM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSGRTL_HYD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSGRTM_HYD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSGRTL_ADD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSGRTM_ADD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!!! #include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHQE_GRP',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NPROMA=>YDGEOMETRY%YRDIM%NPROMA)

!     ------------------------------------------------------------------

!*       1.    PSEUDO-HYDROSTATIC PART GRP_HYD.
!              --------------------------------

IF (.NOT.LVERTFE) THEN

  ! * First get "grad[Phi]" at half levels.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSGRTL_HYD(JROF,JLEV)=PHIHL(JROF,JLEV)
      ZSGRTM_HYD(JROF,JLEV)=PHIHM(JROF,JLEV)
    ENDDO
  ENDDO

  ! * Calculation of [ grad(Phi) + R Tt grad(log(prehyd)) ]
  !   at full levels (cf. what is done in GPGRGEO to compute "grad(Phi)"
  !   at full levels, but replacing (alphl,alphm) by (alphpll,alphplm)):

  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSGRTL_HYD(JROF,JLEV)=ZSGRTL_HYD(JROF,JLEV)&
       & +(PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTL(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLL)*PRT(JROF,JLEV))
      ZSGRTM_HYD(JROF,JLEV)=ZSGRTM_HYD(JROF,JLEV)&
       & +(PXYB(JROF,JLEV,YYTXYB%M_ALPH)*PRTM(JROF,JLEV)&
       & +PXYBDER(JROF,JLEV,YYTXYBDER%M_ALPHPLM)*PRT(JROF,JLEV))
    ENDDO
  ENDDO

ELSEIF (LVERTFE) THEN

  ! * Use (PHIFL,PHIFM) because (PHIHL,PHIHM) is not available in this case.
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZSGRTL_HYD(JROF,JLEV)=PHIFL(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREL(JROF)
      ZSGRTM_HYD(JROF,JLEV)=PHIFM(JROF,JLEV) &
       & +PRT(JROF,JLEV)*PXYB(JROF,JLEV,YYTXYB%M_RTGR)*PREM(JROF)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    ADDITIONAL CONTRIBUTION GRP_ADD.
!              --------------------------------

! * VFE/VFD choice is hidden in PDEL_QCHAF.
DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZSGRTL_ADD(JROF,JLEV)=PDEL_QCHAF(JROF,JLEV)*PHIFL(JROF,JLEV)/PXYB(JROF,JLEV,YYTXYB%M_LNPR)&
     & +PRT(JROF,JLEV)*PQCHAL(JROF,JLEV)
    ZSGRTM_ADD(JROF,JLEV)=PDEL_QCHAF(JROF,JLEV)*PHIFM(JROF,JLEV)/PXYB(JROF,JLEV,YYTXYB%M_LNPR)&
     & +PRT(JROF,JLEV)*PQCHAM(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    FINAL CALCULATION.
!              ------------------

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PSGRTL(JROF,JLEV)=PEQCHAF(JROF,JLEV)*(ZSGRTL_HYD(JROF,JLEV)+ZSGRTL_ADD(JROF,JLEV))
    PSGRTM(JROF,JLEV)=PEQCHAF(JROF,JLEV)*(ZSGRTM_HYD(JROF,JLEV)+ZSGRTM_ADD(JROF,JLEV))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHQE_GRP',1,ZHOOK_HANDLE)
END SUBROUTINE GNHQE_GRP
