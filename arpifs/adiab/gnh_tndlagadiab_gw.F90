!OCL  NOEVAL
SUBROUTINE GNH_TNDLAGADIAB_GW( &
 ! --- INPUT -----------------------------------------------------------------
 & KFLEV,KPROMA,KSTART,KPROF, &
 & POROGL,POROGM,POROGLM,POROGLL,POROGMM, &
 & PUS,PVS,PTNDUS,PTNDVS, &
 & PDEP,PREF,PREH, &
 ! --- OUTPUT ----------------------------------------------------------------
 & PTNDGWH_LAP,PTNDGWH_OTH,PTNDGWF_OTH,PDBBC &
 & )  

!**** *GNH_TNDLAGADIAB_GW* - Computation of the adiabatic contribution of
!                            [D (gw) / Dt] in the NH model.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (gw) / Dt] in the NH model.
!     Upper air and surface [D (gw) / Dt] are computed.

!     Upper air [D (gw) / Dt]:
!      [D (gw) / Dt]_adiab = g**2 ( (d pre/ d prehyd) - 1 )

!     Surface [D (gw) / Dt]:
!      a temporal derivation of the lower boundary condition
!      [gw]_surf = V_surf grad[Phi_surf]
!      is done; that yields:
!      [D [gw]_surf / Dt]_adiab = [D V_surf / Dt] grad[Phi_surf]
!                                 + V_surf . [V_surf . grad[grad[Phi_surf]]]

!     For the finite difference vertical discretisation, the upper air
!      [D (gw) / Dt] is computed at half levels.

!     For the finite element vertical discretisation, the upper air
!      [D (gw) / Dt] is computed at full levels.

!     There is a separate treatment for the Laplacian part and the non-Laplacian
!     part (the non-Laplacian part is zero in the thin layer system of eqns).

!**   Interface.
!     ----------
!        *CALL* *GNH_TNDLAGADIAB_GW(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KFLEV     : number of levels.
!           KPROMA    : horizontal dimension.
!           KSTART    : start of work.
!           KPROF     : working length.
!           POROGL    : zonal comp. of grad(surf orography).
!           POROGM    : merid comp. of grad(surf orography).
!           POROGLM   : -I
!           POROGLL   :  I- second order derivatives of "surf orography".
!           POROGMM   : -I
!           PUS       : surface U wind.
!           PVS       : surface V wind.
!           PTNDUS    : [DU/Dt]_surf.
!           PTNDVS    : [DV/Dt]_surf.
!           PDEP      : (pre - prehyd) at full levels.
!           PREF      : "prehyd" at full levels.
!           PREH      : "prehyd" at half levels.

!         * OUTPUT:
!           PTNDGWH_LAP: [D (gw) / Dt]_adiab at half levels (Laplacian part).
!           PTNDGWH_OTH: [D (gw) / Dt]_adiab at half levels (other contribs).
!           PTNDGWF_OTH: [D (gw) / Dt]_adiab at full levels (other contribs).
!           PDBBC      : (1/g**2) [D (gw)_surf / Dt]_adiab.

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
!        Original : 08-Dec-2004
!        J. Vivoda and K. Yessad (Oct 2007): VFE implementation
!     ------------------------------------------------------------------

USE YOMCST   , ONLY : RG
USE YOMDYNA  , ONLY : LGWADV
USE YOMCVER  , ONLY : LVERTFE  ,LVFE_LAPL,LVFE_LAPL_BC
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDUS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDVS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEP(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREF(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGWH_LAP(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGWH_OTH(KPROMA,0:KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTNDGWF_OTH(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBC(KPROMA)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZRG2,ZJACOB,ZACUGF,ZACVGF
LOGICAL :: LLVFE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_GW',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF UPPER AIR [D (gw) / Dt]_adiab
!              --------------------------------------------

ZRG2=RG*RG
LLVFE=LVERTFE.AND.LVFE_LAPL

IF (LLVFE.AND.LVFE_LAPL_BC) THEN

  ! * PTNDGWH_LAP is not computed; compute only PTNDGWF_OTH
  !   (k.y.: this quantity will be non-zero in the deep-layer system)
  PTNDGWF_OTH(KSTART:KPROF,1:KFLEV)=0.0_JPRB

ELSEIF (LLVFE.AND.(.NOT.LVFE_LAPL_BC)) THEN

  ! * PTNDGWH_LAP is not computed (excepted at half levels 0 and 1);
  !   compute only PTNDGWF_OTH
  !   (k.y.: this quantity will be non-zero in the deep-layer system)
  PTNDGWF_OTH(KSTART:KPROF,1:KFLEV)=0.0_JPRB

  ! * Half levels 1 and KFLEV-1.
  DO JLEV=1,KFLEV-1,KFLEV-2
    DO JROF=KSTART,KPROF
      PTNDGWH_LAP(JROF,JLEV)=ZRG2* &
       & (PDEP(JROF,JLEV+1)-PDEP(JROF,JLEV))/(PREF(JROF,JLEV+1)-PREF(JROF,JLEV))
      PTNDGWH_OTH(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

  ! * Top of the model.
  !   [d (pre-prehyd) / d prehyd]_[l=1] is computed by
  !   [ (pre-prehyd)_[l=1] ]/[prehyd_[l=1] - prehyd_[top]]
  !   and (pre-prehyd)_[top] is assumed to be equal to zero.
  DO JROF=KSTART,KPROF
    PTNDGWH_LAP(JROF,0)=ZRG2*PDEP(JROF,1)/(PREF(JROF,1)-PREH(JROF,0))
    PTNDGWH_OTH(JROF,0)=0.0_JPRB
  ENDDO

ELSE

  ! * Half levels 1 to nflevg-1.
  DO JLEV=1,KFLEV-1
    DO JROF=KSTART,KPROF
      PTNDGWH_LAP(JROF,JLEV)=ZRG2* &
       & (PDEP(JROF,JLEV+1)-PDEP(JROF,JLEV))/(PREF(JROF,JLEV+1)-PREF(JROF,JLEV))
      PTNDGWH_OTH(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

  ! * Top of the model.
  !   [d (pre-prehyd) / d prehyd]_[l=1] is computed by
  !   [ (pre-prehyd)_[l=1] ]/[prehyd_[l=1] - prehyd_[top]]
  !   and (pre-prehyd)_[top] is assumed to be equal to zero.
  DO JROF=KSTART,KPROF
    PTNDGWH_LAP(JROF,0)=ZRG2*PDEP(JROF,1)/(PREF(JROF,1)-PREH(JROF,0))
    PTNDGWH_OTH(JROF,0)=0.0_JPRB
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF [D [gw]_surf / Dt]_adiab
!              ---------------------------------------

IF (.NOT.LGWADV) THEN
  DO JROF=KSTART,KPROF
    ZJACOB=POROGLL(JROF)*PUS(JROF)*PUS(JROF) &
     & + POROGMM(JROF)*PVS(JROF)*PVS(JROF) &
     & + 2.0_JPRB*POROGLM(JROF)*PUS(JROF)*PVS(JROF)
    ZACUGF=PTNDUS(JROF)*POROGL(JROF)
    ZACVGF=PTNDVS(JROF)*POROGM(JROF)
    PDBBC(JROF)=-ZACUGF-ZACVGF-ZJACOB
  ENDDO
  IF (.NOT.(LLVFE.AND.LVFE_LAPL_BC)) THEN
    DO JROF=KSTART,KPROF
      PTNDGWH_LAP(JROF,KFLEV)=-PDBBC(JROF)
      PTNDGWH_OTH(JROF,KFLEV)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_TNDLAGADIAB_GW',1,ZHOOK_HANDLE)
END SUBROUTINE GNH_TNDLAGADIAB_GW
