!OCL  NOEVAL
SUBROUTINE GNH_TNDLAGADIAB_SVD(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY, KFLEV,KPROMA,KST,KPROF,&
 & PUF,PVF,PUH,PVH,PRDPHI,PGWH,PGWF,PGWHL,PGWHM,PGWFL,PGWFM,PDVER,PDIV,P3DIVG,&
 & PTNDGWH_LAP,PTNDGWH_OTH,PTNDGWF_OTH,&
 & PDEP,PREH,PREF,PDELP,PLNPR,PRDLR,&
 ! --- OUTPUT ----------------------------------------------------------------
 & PTNDVD&
 & )  

!**** *GNH_TNDLAGADIAB_SVD* - Computation of the adiabatic contribution of
!                             [D (svd) / Dt] in the NH model.
!                             "svd" is the vertical divergence variable.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (svd) / Dt] in the NH model
!     at full levels.
!     For svd=d4 (NVDVAR=4) the lagrangian tendency currently computed
!     is [D (dver) / Dt]_adiab (and not [D (dqua) / Dt]_adiab).

!     Thin layer NH model:

!      For svd=dver, expression of this tendency is:
!       [D (dver) / Dt]_adiab =
!        dver (D-D3)
!        - [pre/(Rd T)] [ d [ [D (Gw) / Dt]_adiab ] / d prehyd ]
!        + [pre/(Rd T)] grad(Gw).[ d V / d prehyd ]
!      which can be rewritten:
!       [D (dver) / Dt]_adiab =
!        dver (D-D3)
!        - [pre/(Rd T prehyd)] [ d [ [D (Gw) / Dt]_adiab ] / d log(prehyd) ]
!        + [pre/(Rd T prehyd)] grad(Gw).[ d V / d log(prehyd) ]

!      Calculation of the Laplacien term with VFE:
!      the Laplacian term:
!       d [ d (pre - prehyd) / d prehyd ]/ d eta
!      is rewritten as the sum of two terms:
!       (1/prehyd) * d[(pre - prehyd)/prehyd]/d eta * d[(d eta/d prehyd) prehyd**2]/d eta
!       + d eta/d(log(prehyd)) (d**2 [(pre - prehyd)/prehyd]/d eta**2)

!     Deep layer NH model: additional terms occur (not detailed); in this case
!      the input gradient terms contain (r/a).grad(...) (for example for quantities
!      PGWHL, PGWHM, PGWFL, PGWFM), and additional
!      multiplications by (a/r) are required to retrieve grad from (r/a).grad.

!**   Interface.
!     ----------
!        *CALL* *GNH_TNDLAGADIAB_SVD(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KFLEV     : number of levels.
!           KPROMA    : horizontal dimension.
!           KST       : start of work.
!           KPROF     : working length.
!           PUF       : U-wind at full levels.
!           PVF       : V-wind at full levels.
!           PUH       : U-wind at half levels.
!           PVH       : V-wind at half levels.
!           PRDPHI    : term "pre / (Rd T prehyd delta)" at full levels.
!           PGWH      : Gw at half levels.
!           PGWF      : Gw at full levels.
!           PGWHL     : zonal comp. of grad(Gw) at half levels.
!           PGWHM     : merid comp. of grad(Gw) at half levels.
!           PGWFL     : zonal comp. of grad(Gw) at full levels.
!           PGWFM     : merid comp. of grad(Gw) at full levels.
!           PDVER     : vertical divergence "dver" at full levels.
!           PDIV      : horizontal divergence at full levels.
!           P3DIVG    : total divergence D3 at full levels.
!           PTNDGWH_LAP: tendency [D (Gw) / Dt]_adiab at half levels (Lapl term)
!           PTNDGWH_OTH: tendency [D (Gw) / Dt]_adiab at half levels (other)
!           PTNDGWF_OTH: tendency [D (Gw) / Dt]_adiab at full levels (other)
!           PDEP      : (pre-prehyd) at full levels.
!           PREH      : prehyd at half levels.
!           PREF      : prehyd at full levels.
!           PDELP     : [Delta prehyd] at full levels.
!           PLNPR     : quantity "delta" at full levels.
!           PRDLR     : array containing "r/a", "a/r", "grad(r/a)".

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
!        K. YESSAD (after routine GNHPDVD).

!     Modifications.
!     --------------
!   Original : 08-Dec-2004
!   J. Vivoda and K. Yessad (Oct 2007): VFE implementation.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2009): LRWSDLW,LRWSDLR,LRWSDLG=T,T,T in NH model for LGWADV=F.
!   J. Vivoda and P. Smolikova (Sep 2017): new options for VFE-NH
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCVER      , ONLY : LVERTFE, LVFE_LAPL, LVFE_Z_TERM, LVFE_LAPL_BC, &
 &                        LVFE_GW, NVFE_DERBC
USE YOMCST       , ONLY : RG, RA
USE YOMDYNA      , ONLY : NVDVAR, LRWSDLW, LRWSDLR, LRWSDLR2, LRWSDLG
USE PAR_RDLR     , ONLY : JP_RSAF, JP_RSAFL, JP_RSAFM, JP_RSAH, JP_RSAHL,&
 &                        JP_RSAHM, JP_ASRF, JP_ASRH, JP_DIMR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHL(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWFL(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWFM(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGWH_LAP(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGWH_OTH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGWF_OTH(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEP(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR(KPROMA,0:KFLEV,JP_DIMR) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDVD(KPROMA,KFLEV)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV,IOPT
REAL(KIND=JPRB) :: ZRG2, ZDETA, Z2SAG
REAL(KIND=JPRB) :: ZLVGW(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZOTH(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZLAPL(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDX(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDDX(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPI2MDETA(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZIN(KPROMA,0:KFLEV+1)
REAL(KIND=JPRB) :: ZDUF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDVF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHL(KPROMA,0:KFLEV),ZHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZRDPHI(KPROMA,KFLEV)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verdisint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_SVD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    PRELIMINARY CALCULATIONS
!              ------------------------

ZRG2=RG*RG
Z2SAG=2.0_JPRB/(RG*RA)

IF (LRWSDLR.AND..NOT.LRWSDLR2) THEN
  ! compute "(r**2/a**2) pre / (Rd T prehyd delta)" in ZRDPHI.
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZRDPHI(JROF,JLEV)=&
       & PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF)*PRDPHI(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  ! compute "pre / (Rd T prehyd delta)" in ZRDPHI.
  ZRDPHI(KST:KPROF,1:KFLEV)=PRDPHI(KST:KPROF,1:KFLEV)
ENDIF

!     ------------------------------------------------------------------

!*       1.    LAPLACIAN CONTRIBUTION OF (D Gw/D t)
!              ------------------------------------

ZLAPL=0.0_JPRB

IF (LVERTFE.AND.LVFE_LAPL) THEN

  IF (LRWSDLR.AND.LRWSDLR2) THEN
    ! very tricky case, not yet coded.
    ! ky: I don't know how to deal with term
    ! "(r**2/a**2) [D(Gw)/Dt]_lapl" in this case (must the residual
    ! "(r**2/a**2 - 1) [D(Gw)/Dt]_lapl" be discretised according to
    ! LVFE_LAPL or LVFE_GW? how to discretise it?).
    CALL ABOR1(' GNH_TNDLAGADIAB_SVD 1.1: not yet coded case')
  ENDIF

  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZIN(JROF,JLEV)=PDEP(JROF,JLEV)/PREF(JROF,JLEV)
    ENDDO
  ENDDO
  ZIN(KST:KPROF,0)=0.0_JPRB
  ZIN(KST:KPROF,KFLEV+1)=ZIN(KST:KPROF,KFLEV)
  IF (NVFE_DERBC==2) THEN
    ! Implicit BC not allowed here (set KBC=3).
    CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX,KBC=3)
    CALL VERDISINT(YDGEOMETRY%YRVFE,'DDER','01',KPROMA,KST,KPROF,KFLEV,ZIN,ZDDX,KBC=3)
  ELSE
    CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX)
    CALL VERDISINT(YDGEOMETRY%YRVFE,'DDER','01',KPROMA,KST,KPROF,KFLEV,ZIN,ZDDX)
  ENDIF

  ! d/deta (pi^2/[d pi/d eta])
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      ZIN(JROF,JLEV)=(PREF(JROF,JLEV)**2)/(PDELP(JROF,JLEV)*YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV))
    ENDDO
  ENDDO
  DO JROF=KST,KPROF
    ZIN(JROF,0)=PREH(JROF,0)*PREH(JROF,0)/(PDELP(JROF,1)*YDGEOMETRY%YRVETA%VFE_RDETAH(1))
    ZIN(JROF,KFLEV+1)=PREH(JROF,KFLEV)*PREH(JROF,KFLEV) &
     & /(PDELP(JROF,KFLEV)*YDGEOMETRY%YRVETA%VFE_RDETAH(KFLEV))
  ENDDO
  CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZPI2MDETA)

  IF(LVFE_LAPL_BC)THEN

    DO JLEV=1,KFLEV
      ZDETA=1.0_JPRB/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
      DO JROF=KST,KPROF
        ZLAPL(JROF,JLEV) = -ZRG2*ZRDPHI(JROF,JLEV)* ( &
         & ZPI2MDETA(JROF,JLEV)*ZDX(JROF,JLEV)*ZDETA/PREF(JROF,JLEV) &
         & + ZDDX(JROF,JLEV)*ZDETA*ZDETA/PLNPR(JROF,JLEV))
      ENDDO
    ENDDO

  ELSE

    DO JLEV=2,KFLEV-1
      ZDETA=1.0_JPRB/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
      DO JROF=KST,KPROF
        ZLAPL(JROF,JLEV) = -ZRG2*ZRDPHI(JROF,JLEV)* ( &
         & ZPI2MDETA(JROF,JLEV)*ZDX(JROF,JLEV)*ZDETA/PREF(JROF,JLEV) &
         & + ZDDX(JROF,JLEV)*ZDETA*ZDETA/PLNPR(JROF,JLEV))
      ENDDO
    ENDDO

    DO JROF=KST,KPROF
      ZLAPL(JROF,1)=-ZRDPHI(JROF,1)* &
       & (PTNDGWH_LAP(JROF,1)-PTNDGWH_LAP(JROF,0))
      ZLAPL(JROF,KFLEV)=-ZRDPHI(JROF,KFLEV)* &
       & (PTNDGWH_LAP(JROF,KFLEV)-PTNDGWH_LAP(JROF,KFLEV-1))
    ENDDO

  ENDIF

ELSE

  IF (LRWSDLR.AND.LRWSDLR2) THEN
    ! ky: numerical stability of this discretisation remains to be checked,
    ! in particuliar when used in small planet simulations!
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZLAPL(JROF,JLEV)=-ZRDPHI(JROF,JLEV)* &
         & (PRDLR(JROF,JLEV,JP_RSAH)*PRDLR(JROF,JLEV,JP_RSAH)*PTNDGWH_LAP(JROF,JLEV) &
         & -PRDLR(JROF,JLEV-1,JP_RSAH)*PRDLR(JROF,JLEV-1,JP_RSAH)*PTNDGWH_LAP(JROF,JLEV-1))
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZLAPL(JROF,JLEV)=-ZRDPHI(JROF,JLEV)* &
         & (PTNDGWH_LAP(JROF,JLEV)-PTNDGWH_LAP(JROF,JLEV-1))
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    OTHER CONTRIBUTIONS OF (D Gw/D t)
!              ---------------------------------

! * ZOTH is non-zero for deep-layer formulation only.

ZOTH(KST:KPROF,1:KFLEV)=0.0_JPRB

IF (LRWSDLR.AND.LRWSDLR2) THEN
  ! Input PTNDGWF_OTH and PTNDGWH_OTH are not zero in this case.
  ! Prior the vertical differentiation, we must convert [D(Gw)/Dt]_oth
  ! into [D((r**2/a**2) Gw)/Dt]_oth.
  ! [D((r**2/a**2) Gw)/Dt]_oth = (r**2/a**2) [D(Gw)/Dt]_oth + 2/(Ga) (r/a) (Gw)**2
  IF (LVERTFE .AND. LVFE_GW) THEN
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZIN(JROF,JLEV)= &
         & PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF)*PTNDGWF_OTH(JROF,JLEV) &
         & + Z2SAG*PRDLR(JROF,JLEV,JP_RSAF)*PGWF(JROF,JLEV)*PGWF(JROF,JLEV)
      ENDDO 
    ENDDO

    ZIN(KST:KPROF,0)=ZIN(KST:KPROF,1)
    ZIN(KST:KPROF,KFLEV+1)=ZIN(KST:KPROF,KFLEV)
    IF (NVFE_DERBC==2) THEN
      ! Implicit BC not allowed here (set KBC=3).
      CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX,KBC=3)
    ELSE
      CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX)
    ENDIF

    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZOTH(JROF,JLEV)=-ZRDPHI(JROF,JLEV)*ZDX(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZOTH(JROF,JLEV)=-ZRDPHI(JROF,JLEV) &
         & *(PRDLR(JROF,JLEV,JP_RSAH)*PRDLR(JROF,JLEV,JP_RSAH)*PTNDGWH_OTH(JROF,JLEV) &
         & -PRDLR(JROF,JLEV-1,JP_RSAH)*PRDLR(JROF,JLEV-1,JP_RSAH)*PTNDGWH_OTH(JROF,JLEV-1) &
         & + Z2SAG*PRDLR(JROF,JLEV,JP_RSAH)*PGWH(JROF,JLEV)*PGWH(JROF,JLEV) &
         & - Z2SAG*PRDLR(JROF,JLEV-1,JP_RSAH)*PGWH(JROF,JLEV-1)*PGWH(JROF,JLEV-1))
      ENDDO
    ENDDO
  ENDIF
ELSEIF (LRWSDLW.OR.(LRWSDLR.AND..NOT.LRWSDLR2).OR.LRWSDLG) THEN
  ! Input PTNDGWF_OTH and PTNDGWH_OTH are not zero in this case.
  IF (LVERTFE .AND. LVFE_GW) THEN
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZIN(JROF,JLEV)=PTNDGWF_OTH(JROF,JLEV)
      ENDDO 
    ENDDO
    ZIN(KST:KPROF,0)=PTNDGWF_OTH(KST:KPROF,1)
    ZIN(KST:KPROF,KFLEV+1)=PTNDGWF_OTH(KST:KPROF,KFLEV)
    IF (NVFE_DERBC==2) THEN
      ! Implicit BC not allowed here (set KBC=3).
      CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX,KBC=3)
    ELSE
      CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','00',KPROMA,KST,KPROF,KFLEV,ZIN,ZDX)
    ENDIF

    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZOTH(JROF,JLEV)=-ZRDPHI(JROF,JLEV)*ZDX(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZOTH(JROF,JLEV)=-ZRDPHI(JROF,JLEV) &
         & *(PTNDGWH_OTH(JROF,JLEV)-PTNDGWH_OTH(JROF,JLEV-1))
      ENDDO
    ENDDO
  ENDIF
  IF (LRWSDLR.AND..NOT.LRWSDLR2) THEN
    ! add 2 w/r dver = 2/(aG) (Gw) (a/r) dver to ZOTH.
    DO JLEV=1,KFLEV
      DO JROF=KST,KPROF
        ZOTH(JROF,JLEV)=ZOTH(JROF,JLEV) &
          & + Z2SAG*PGWF(JROF,JLEV)*PRDLR(JROF,JLEV,JP_ASRF)*PDVER(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    Z-TERM
!              ------

IF (NVDVAR == 3 .OR. NVDVAR == 4) THEN
  ! ky: IOPT: two possible options and I don't know which is the best one.
  IOPT=1
  IF (LRWSDLR.AND.LRWSDLR2) THEN
    ! Compute there (p/(R_dT)) grad((r**2/a**2) Gw).(dV/dprehyd)
    !  = (p/(R_dT)) (r**2/a**2) grad(Gw).(dV/dprehyd)
    !  + (p/(R_dT)) (2 r/a) Gw grad(r/a).(dV/dprehyd);
    ! For VFE some multiplications by (r/a) and (a/r) compensate each other and
    !  formulae can be simplified (replace (r**2/a**2)*(a/r) by (r/a))
    IF ( LVERTFE .AND. LVFE_Z_TERM ) THEN
      ZIN(KST:KPROF,0)       = 0.0_JPRB
      ZIN(KST:KPROF,KFLEV+1) = 0.0_JPRB
      IF (NVFE_DERBC==1) THEN
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF,KBC=0)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF,KBC=0)
      ELSE
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF)
      ENDIF

      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=PRDLR(JROF,JLEV,JP_RSAF)&
           & *ZRDPHI(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)*&
           & (PGWFL(JROF,JLEV)*ZDUF(JROF,JLEV)+PGWFM(JROF,JLEV)*ZDVF(JROF,JLEV))&
           & + 2.0_JPRB*PGWF(JROF,JLEV)*ZRDPHI(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)*&
           & (PRDLR(JROF,JLEV,JP_RSAFL)*ZDUF(JROF,JLEV)&
           & +PRDLR(JROF,JLEV,JP_RSAFM)*ZDVF(JROF,JLEV))
        ENDDO
      ENDDO
    ELSEIF (IOPT == 1) THEN
      ! Pre-compute grad((r**2/a**2) Gw)
      !  = (r/a) [(r/a) grad(Gw)] + 2 Gw [(r/a) grad(r/a)] in (ZHL,ZHM).
      ! That gives a discretisation where all metric terms are at half levels.
      DO JLEV=0,KFLEV
        DO JROF=KST,KPROF
          ZHL(JROF,JLEV)=PRDLR(JROF,JLEV,JP_RSAH)*PGWHL(JROF,JLEV) &
           & + 2.0_JPRB*PGWH(JROF,JLEV)*PRDLR(JROF,JLEV,JP_RSAHL)
          ZHM(JROF,JLEV)=PRDLR(JROF,JLEV,JP_RSAH)*PGWHM(JROF,JLEV) &
           & + 2.0_JPRB*PGWH(JROF,JLEV)*PRDLR(JROF,JLEV,JP_RSAHM)
        ENDDO
      ENDDO
      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=((PUH(JROF,JLEV)-PUF(JROF,JLEV))*ZHL(JROF,JLEV)&
           & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*ZHM(JROF,JLEV)&
           & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*ZHL(JROF,JLEV-1)&
           & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*ZHM(JROF,JLEV-1)&
           & )*ZRDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ELSEIF (IOPT == 2) THEN
      ! Alternate way to treat the Z-term:
      !  consider separately the grad(Gw) and grad(r/a) terms.
      !  apply the Z-discretisation to each of the grad(Gw).(dV/dprehyd) and
      !  grad(r/a).(dV/dprehyd) terms; evaluate factors (p/(R_dT)) (r**2/a**2)
      !  and (p/(R_dT)) (2 r/a) Gw at full levels in all cases.
      ! That gives a discretisation which mixes full-level and half-level metric terms.
      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=( &
           &  (PUH(JROF,JLEV)-PUF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PGWHL(JROF,JLEV)&
           & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PGWHM(JROF,JLEV)&
           & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PGWHL(JROF,JLEV-1)&
           & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PGWHM(JROF,JLEV-1)&
           & )*ZRDPHI(JROF,JLEV)*PRDLR(JROF,JLEV,JP_RSAF)*PRDLR(JROF,JLEV,JP_RSAF) &
           & + ((PUH(JROF,JLEV)-PUF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PRDLR(JROF,JLEV,JP_RSAHL)&
           & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PRDLR(JROF,JLEV,JP_RSAHM)&
           & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PRDLR(JROF,JLEV-1,JP_RSAHL)&
           & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PRDLR(JROF,JLEV-1,JP_RSAHM)&
           & )*ZRDPHI(JROF,JLEV)*2.0_JPRB*PRDLR(JROF,JLEV,JP_RSAF)*PGWF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ELSEIF(LRWSDLR.AND..NOT.LRWSDLR2) THEN
    ! Compute [(r**2/a**2) (p/(R_dT))] (a/r) [(r/a) grad(Gw)].(dV/dprehyd)
    IF ( LVERTFE .AND. LVFE_Z_TERM ) THEN
      ZIN(KST:KPROF,0)       = 0.0_JPRB
      ZIN(KST:KPROF,KFLEV+1) = 0.0_JPRB
      IF (NVFE_DERBC==1) THEN
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF,KBC=0)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF,KBC=0)
      ELSE
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF)
      ENDIF

      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=PRDLR(JROF,JLEV,JP_ASRF)&
           & *ZRDPHI(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)*&
           & (PGWFL(JROF,JLEV)*ZDUF(JROF,JLEV)+PGWFM(JROF,JLEV)*ZDVF(JROF,JLEV))
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=( &
           &  (PUH(JROF,JLEV)-PUF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PGWHL(JROF,JLEV)&
           & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PRDLR(JROF,JLEV,JP_ASRH)*PGWHM(JROF,JLEV)&
           & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PGWHL(JROF,JLEV-1)&
           & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PRDLR(JROF,JLEV-1,JP_ASRH)*PGWHM(JROF,JLEV-1)&
           & )*ZRDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    ! Compute (p/(R_dT)) grad(Gw).(dV/dprehyd)
    IF ( LVERTFE .AND. LVFE_Z_TERM ) THEN
      ! vertical derivatives of wind
      ZIN(KST:KPROF,0)       = 0.0_JPRB
      ZIN(KST:KPROF,KFLEV+1) = 0.0_JPRB
      IF (NVFE_DERBC==1) THEN
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF,KBC=0)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF,KBC=0)
      ELSE
        ZIN(KST:KPROF,1:KFLEV) = PUF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDUF)
        ZIN(KST:KPROF,1:KFLEV) = PVF(KST:KPROF,1:KFLEV)
        CALL VERDISINT(YDGEOMETRY%YRVFE,'FDER','11',KPROMA,KST,KPROF,KFLEV,ZIN,ZDVF)
      ENDIF

      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=ZRDPHI(JROF,JLEV)/YDGEOMETRY%YRVETA%VFE_RDETAH(JLEV)*&
           & (PGWFL(JROF,JLEV)*ZDUF(JROF,JLEV)+PGWFM(JROF,JLEV)*ZDVF(JROF,JLEV))
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,KFLEV
        DO JROF=KST,KPROF
          ZLVGW(JROF,JLEV)=((PUH(JROF,JLEV)-PUF(JROF,JLEV))*PGWHL(JROF,JLEV)&
           & +(PVH(JROF,JLEV)-PVF(JROF,JLEV))*PGWHM(JROF,JLEV)&
           & +(PUF(JROF,JLEV)-PUH(JROF,JLEV-1))*PGWHL(JROF,JLEV-1)&
           & +(PVF(JROF,JLEV)-PVH(JROF,JLEV-1))*PGWHM(JROF,JLEV-1)&
           & )*ZRDPHI(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF [D (svd) / Dt]_adiab: SUM OF ALL CONTRIBS
!              --------------------------------------------------------

IF (NVDVAR == 3 .OR. NVDVAR == 4) THEN
  DO JLEV=1,KFLEV
    DO JROF=KST,KPROF
      PTNDVD(JROF,JLEV)=PDVER(JROF,JLEV)*(PDIV(JROF,JLEV)-P3DIVG(JROF,JLEV)) &
        & +ZLAPL(JROF,JLEV)+ZOTH(JROF,JLEV)+ZLVGW(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_SVD',1,ZHOOK_HANDLE)
END SUBROUTINE GNH_TNDLAGADIAB_SVD
