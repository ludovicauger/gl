!OCL  NOEVAL
SUBROUTINE GNHQE_TNDLAGADIAB_SVD(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,KST,KPROF,&
 & PUF,PVF,PUH,PVH,PRDPHI,PGWHL,PGWHM,PGWFL,PGWFM,PDVER,PNHX,PTNDGWH_LAP,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PTNDVD&
 & )  

!**** *GNHQE_TNDLAGADIAB_SVD* - Computation of the adiabatic contribution of
!                               [D (svd) / Dt] in the NHQE model.
!                               "svd" is the vertical divergence variable.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (svd) / Dt] in the NHQE model at full levels.
!     For svd=d4 (NVDVAR=4) the lagrangian tendency currently computed
!     is [D (dver) / Dt]_adiab (and not [D (dqua) / Dt]_adiab).

!     For svd=dver, expression of this tendency is:
!       [D (dver) / Dt]_adiab
!        = - dver (dver+NHX) - [(R Tt)] [ d [ [D (Gw) / Dt]_adiab ] / d log(prehyd) ] + [(R Tt)] grad(Gw).[ d V / d log(prehyd) ]
!        = - dver * d4       - [(R Tt)] [ d [ [D (Gw) / Dt]_adiab ] / d log(prehyd) ] + [(R Tt)] grad(Gw).[ d V / d log(prehyd) ]

!     Calculation of the Laplacien term with VFE: to be studied later, not yet coded.

!**   Interface.
!     ----------
!        *CALL* *GNHQE_TNDLAGADIAB_SVD(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           YDGEOMETRY: structure containing geometry.
!           KST       : start of work.
!           KPROF     : working length.
!           PUF       : U-wind at full levels.
!           PVF       : V-wind at full levels.
!           PUH       : U-wind at half levels.
!           PVH       : V-wind at half levels.
!           PRDPHI    : term "1 / (R Tt delta)" at full levels.
!           PGWHL     : zonal comp. of grad(Gw) at half levels.
!           PGWHM     : merid comp. of grad(Gw) at half levels.
!           PGWFL     : zonal comp. of grad(Gw) at full levels.
!           PGWFM     : merid comp. of grad(Gw) at full levels.
!           PDVER     : vertical divergence "dver" at full levels.
!           PNHX      : NHX-term at full levels.
!           PTNDGWH_LAP: tendency [D (Gw) / Dt]_adiab at half levels (Lapl term)

!         * OUTPUT:
!           PTNDVD    : tendency [D (svd) / Dt]_adiab at full levels.

!         Remark: input data PUF to PTNDGWH are at time t.

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        See documentations Arpege about the NH model.

!     Author.
!     -------
!        K. YESSAD (after routine GNH_TNDLAGADIAB_SVD).
!        Original : March 2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE, LVFE_LAPL, LVFE_Z_TERM, LVFE_GW, LVFE_DELNHPRE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHM(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWFM(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGWH_LAP(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDVD(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZLVGW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZOTH(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZLAPL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDUF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDVF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHQE_TNDLAGADIAB_SVD',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & RDERI=>YDGEOMETRY%YRVFE%RDERI,VFE_RDETAH=>YDGEOMETRY%YRVETA%VFE_RDETAH)

!     ------------------------------------------------------------------

!*       1.    LAPLACIAN CONTRIBUTION OF (D Gw/D t)
!              ------------------------------------

ZLAPL=0.0_JPRB

IF (LVERTFE.AND.LVFE_LAPL) THEN

  CALL ABOR1(' GNHQE_TNDLAGADIAB_SVD 1.1: option not yet coded')

ELSE

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZLAPL(JROF,JLEV)=-PRDPHI(JROF,JLEV)* &
       & (PTNDGWH_LAP(JROF,JLEV)-PTNDGWH_LAP(JROF,JLEV-1))
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    OTHER CONTRIBUTIONS OF (D Gw/D t)
!              ---------------------------------

IF (LVERTFE.AND.(LVFE_LAPL.OR.LVFE_GW.OR.LVFE_DELNHPRE)) THEN
  !! not sure that ZOTH=0 in these cases, to be studied later.
  CALL ABOR1(' GNHQE_TNDLAGADIAB_SVD 2.1: option not yet coded')
ENDIF

ZOTH(KST:KPROF,1:NFLEVG)=0.0_JPRB

!! Additional remarks for future coding:
!! * Is ZOTH always zero or not in the NHQE model?
!! * It is 0 at least when all the LVFE_.. keys are F (even if LVERTFE=T).
!! * If ZOTH is not 0, we must consider cases LVFE_GW=T and LVFE_GW=F.
!! * If LVFE_GW=F expression of ZOTH must contain PTNDGWH_OTH(.,JLEV)-PTNDGWH_OTH(.,JLEV-1)
!! * If LVFE_GW=T expression of ZOTH must use input PTNDGWF_OTH, a VFE vertical derivative must be computed.
!! * See similar case in GNH_TNDLAGADIAB_SVD.

!     ------------------------------------------------------------------

!*       3.    Z-TERM
!              ------

! Compute (1/(R Tt)) grad(Gw).(dV/delta)
IF ( LVERTFE .AND. LVFE_Z_TERM ) THEN
  CALL ABOR1(' GNHQE_TNDLAGADIAB_SVD 3.1: option not yet coded')
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZLVGW(JROF,JLEV)=((PUH(JROF,JLEV)-PUF(JROF,JLEV))*PGWHL(JROF,JLEV)&
       & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PGWHM(JROF,JLEV)&
       & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PGWHL(JROF,JLEV-1)&
       & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PGWHM(JROF,JLEV-1)&
       & )*PRDPHI(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF [D (svd) / Dt]_adiab: SUM OF ALL CONTRIBS
!              --------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KST,KPROF
    PTNDVD(JROF,JLEV)=-PDVER(JROF,JLEV)*(PDVER(JROF,JLEV)+PNHX(JROF,JLEV)) &
      & +ZLAPL(JROF,JLEV)+ZOTH(JROF,JLEV)+ZLVGW(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHQE_TNDLAGADIAB_SVD',1,ZHOOK_HANDLE)
END SUBROUTINE GNHQE_TNDLAGADIAB_SVD
