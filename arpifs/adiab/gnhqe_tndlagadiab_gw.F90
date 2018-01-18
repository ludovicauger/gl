!OCL  NOEVAL
SUBROUTINE GNHQE_TNDLAGADIAB_GW(&
 ! --- INPUT -----------------------------------------------------------------
 & YDGEOMETRY,KSTART,KPROF,&
 ! --- OPTIONAL INPUT --------------------------------------------------------
 & POROGL,POROGM,POROGLM,POROGLL,POROGMM,&
 & PUS,PVS,PTNDUS,PTNDVS,&
 & PLNPR,PALPH,PREF,PREH,PEVEL,&
 & PKAPH,PEQCHAF,PEQCHAH,&
 ! --- OPTIONAL OUTPUT -------------------------------------------------------
 & PTNDGWH_LAP,PTNDGWH_OTH,&
 & PTNDGWF_LAP,PTNDGWF_OTH,PDBBC&
 & )  

!**** *GNHQE_TNDLAGADIAB_GW* - Computation of the adiabatic contribution of
!                              [D (Gw) / Dt] in the NHQE model.

!     Purpose.
!     --------

!     Computation of the adiabatic contribution of [D (Gw) / Dt] in the NHQE model.
!     Upper air and surface [D (Gw) / Dt] are computed.

!     Upper air [D (Gw) / Dt] for thin layer equations:
!      [D (Gw) / Dt]_adiab = G**2/Kap ( d (prehyd (EQ-1))/ d prehyd) + (Kap-1)*(EQ-1) )
!     where Kap=R/cp and EQ=exp(Kap*Qcha).

!     Surface [D (Gw) / Dt] for thin layer equations:
!      a temporal derivation of the lower boundary condition
!      [Gw]_surf = V_surf grad[Phi_surf]
!      is done; that yields:
!      [D [Gw]_surf / Dt]_adiab = [D V_surf / Dt] grad[Phi_surf]
!                                 + V_surf . [V_surf . grad[grad[Phi_surf]]]
!     Calculations at the surface are useless for LGWADV=T.

!     For the finite difference vertical discretisation, the upper air
!      [D (Gw) / Dt] is computed at half levels, and put in PTNDGWH_LAP.

!     For the finite element vertical discretisation (LVFE_GW=T), the upper air
!      [D (Gw) / Dt] is computed at full levels, and put in PTNDGWF_LAP.

!     It is possible that we need splitting between "_LAP" and "_OTH" contributions for some VFE cases
!     if LGWADV=F (not yet coded)
!     where "d (prehyd (EQ-1))/ d prehyd)" term and "(Kap-1)*(EQ-1)" may require a separate treatment.

!**   Interface.
!     ----------
!        *CALL* *GNHQE_TNDLAGADIAB_GW(...)

!        Explicit arguments :
!        --------------------
!         * INPUT:
!           KSTART    : start of work.
!           KPROF     : working length.

!         * OPTIONAL INPUT:
!           POROGL    : zonal comp. of grad(surf orography).
!           POROGM    : merid comp. of grad(surf orography).
!           POROGLM   : -I
!           POROGLL   :  I- second order derivatives of "surf orography".
!           POROGMM   : -I
!           PUS       : surface U wind.
!           PVS       : surface V wind.
!           PTNDUS    : [DU/Dt]_surf.
!           PTNDVS    : [DV/Dt]_surf.
!           PLNPR     ! "delta" at full levels.
!           PALPH     ! "alpha" at full levels.
!           PREF      : "prehyd" at full levels.
!           PREH      : "prehyd" at half levels.
!           PEVEL     : "etadot dprehyd/deta" (could be required for some VFE discretisation).
!           PKAPH     : "Kap=R/Cp" at half levels.
!           PEQCHAF   : exp(Kap Qcha) at full levels.
!           PEQCHAH   : exp(Kap Qcha) at half levels.

!         * OPTIONAL OUTPUT:
!           Partial contributions are kept separate to allow individual VFE/FD
!           treatment for each term (when possible).
!           PTNDGWH_LAP: [D (Gw) / Dt]_adiab at half levels (Laplacian part).
!           PTNDGWH_OTH: [D (Gw) / Dt]_adiab at half levels (other contribs).
!           PTNDGWF_LAP: [D (Gw) / Dt]_adiab at full levels (Laplacian part).
!           PTNDGWF_OTH: [D (Gw) / Dt]_adiab at full levels (other contribs).
!           PDBBC      : [D (Gw)_surf / Dt]_adiab otherwise.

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
!        K. YESSAD (after routine GNH_TNDLAGADIAB_GW).
!        Original : March 2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE YOMCST       , ONLY : RG
USE YOMDYNA      , ONLY : LGWADV
USE YOMCVER      , ONLY : LVERTFE, LVFE_GW, LVFE_LAPL, LVFE_LAPL_BC, LVFE_DELNHPRE, LVFE_ECMWF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: POROGL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: POROGM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: POROGLM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: POROGLL(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: POROGMM(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PUS(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PVS(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PTNDUS(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PTNDVS(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PLNPR(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PALPH(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PREF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PREH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PEVEL(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PKAPH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PEQCHAF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN)    :: PEQCHAH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PTNDGWH_LAP(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PTNDGWH_OTH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PTNDGWF_LAP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PTNDGWF_OTH(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(OUT)   :: PDBBC(YDGEOMETRY%YRDIM%NPROMA)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF,JLEV
REAL(KIND=JPRB) :: ZRG2,ZJACOB,ZACUGF,ZACVGF
REAL(KIND=JPRB) :: ZDELPREHYDH(YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZDELPREHYDH1,ZZ_10,ZZ_20,ZZ_05,ZE_05
!! REAL(KIND=JPRB) :: ZIN (YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG+1)
!! REAL(KIND=JPRB) :: ZOUT(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG  )
REAL(KIND=JPRB) :: ZDBBC(YDGEOMETRY%YRDIM%NPROMA)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNHQE_TNDLAGADIAB_GW',0,ZHOOK_HANDLE)
ASSOCIATE(NPROMA=>YDGEOMETRY%YRDIM%NPROMA,NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG)

!     ------------------------------------------------------------------

ZRG2=RG*RG

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF [D [Gw]_surf / Dt]_adiab, FOR LGWADV=F ONLY
!              ----------------------------------------------------------

! * note that this piece of code is identical to the NHEE one.
IF (.NOT.LGWADV) THEN

  IF (.NOT.(PRESENT(POROGL).AND.PRESENT(POROGM).AND.PRESENT(POROGLL) &
   & .AND.PRESENT(POROGMM).AND.PRESENT(POROGLM).AND.PRESENT(PUS) &
   & .AND.PRESENT(PVS).AND.PRESENT(PTNDUS).AND.PRESENT(PTNDVS))) &
   & CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 1a: missing optional input arguments!')

  DO JROF=KSTART,KPROF
    ZJACOB=POROGLL(JROF)*PUS(JROF)*PUS(JROF) &
     & + POROGMM(JROF)*PVS(JROF)*PVS(JROF) &
     & + 2.0_JPRB*POROGLM(JROF)*PUS(JROF)*PVS(JROF)
    ZACUGF=PTNDUS(JROF)*POROGL(JROF)
    ZACVGF=PTNDVS(JROF)*POROGM(JROF)
    ZDBBC(JROF)=-ZACUGF-ZACVGF-ZJACOB
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2A.   COMPUTATION OF UPPER AIR [D (Gw) / Dt]_adiab FOR LGWADV=F
!              ---------------------------------------------------------

IF (.NOT.LGWADV) THEN

  IF (LVERTFE.AND.LVFE_LAPL.AND.LVFE_LAPL_BC) THEN

    CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Aa: option not yet coded!')
    !! like in NHEE PTNDGWH_LAP and PTNDGWF_LAP are probably not computed in this case.
    !! but PTNDGWF_OTH may be useful.

    !! Additional remarks for future coding:
    !! * Like in the NHEE model, we may assume that at least a subset of the RHS is hidden
    !!   in a VFE double derivative computed in GNHQE_TNDLAGADIAB_SVD.
    !!   This double derivative must be consistent with the VFE calculation of LLsstar_kap.
    !! * But if some terms have to be computed there, and put in PTNDGWF_OTH,
    !!   we must probably distinguish between LVFE_GW=T and LVFE_GW=F.

  ELSEIF (LVERTFE.AND.LVFE_LAPL.AND.(.NOT.LVFE_LAPL_BC)) THEN

    CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Ac: option not yet coded!')
    !! like in NHEE PTNDGWH_LAP is probably computed only at lbar=0,1,L-1,L, in this case.
    !! like in NHEE PTNDGWF_LAP is probably not computed in this case.
    !! but PTNDGWF_OTH may be useful.

    !! Additional remarks for future coding:
    !! * See above.
    !! * A specific discretisation is used for lh=0,1,nflevg-1 and nflevg.

  ELSE

    IF (.NOT.(PRESENT(PREF).AND.PRESENT(PREH))) &
     & CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Ae: missing optional input arguments!')
    IF (.NOT.(PRESENT(PTNDGWH_LAP))) &
     & CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Af: missing optional output arguments!')

    ! * Half level 1.
    DO JROF=KSTART,KPROF
      ZDELPREHYDH(JROF)=PREF(JROF,2)/PLNPR(JROF,1)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2))
      PTNDGWH_LAP(JROF,1)=ZRG2*( &
       & (PREF(JROF,2)*(PEQCHAF(JROF,2)-1.0_JPRB)-PREF(JROF,1)*(PEQCHAF(JROF,1)-1.0_JPRB)) &
       & /ZDELPREHYDH(JROF) &
       & + (PKAPH(JROF,1)-1.0_JPRB)*(PEQCHAH(JROF,1)-1.0_JPRB) &
       & )/PKAPH(JROF,1)
    ENDDO

    ! * Half levels 2 to nflevg-1.
    DO JLEV=2,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZDELPREHYDH(JROF)=PREF(JROF,JLEV+1)-PREF(JROF,JLEV)
        PTNDGWH_LAP(JROF,JLEV)=ZRG2*( &
         & (PREF(JROF,JLEV+1)*(PEQCHAF(JROF,JLEV+1)-1.0_JPRB)-PREF(JROF,JLEV)*(PEQCHAF(JROF,JLEV)-1.0_JPRB)) &
         & /ZDELPREHYDH(JROF) &
         & + (PKAPH(JROF,JLEV)-1.0_JPRB)*(PEQCHAH(JROF,JLEV)-1.0_JPRB) &
         & )/PKAPH(JROF,JLEV)
      ENDDO
    ENDDO

    ! * Top of the model: Qcha_top is assumed to be equal to zero.
    DO JROF=KSTART,KPROF
      ZZ_10=PEQCHAF(JROF,1)-1.0_JPRB
      ZZ_20=PEQCHAF(JROF,2)-1.0_JPRB
      ZDELPREHYDH1=PREF(JROF,2)/PLNPR(JROF,1)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2))
      ZDELPREHYDH(JROF)=PREF(JROF,1)*ZDELPREHYDH1/(PREF(JROF,2)-PREF(JROF,1))
      ZE_05=(PALPH(JROF,1)*PREF(JROF,2)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2)))/ZDELPREHYDH1
      ZZ_05=(1.0_JPRB-ZE_05)*ZZ_20+ZE_05*ZZ_10
      PTNDGWH_LAP(JROF,0)=ZRG2*( &
       & (PREF(JROF,1)*ZZ_10)/ZDELPREHYDH(JROF) + (PKAPH(JROF,0)-1.0_JPRB)*ZZ_05 &
       & )/PKAPH(JROF,0)
    ENDDO

    ! * Surface.
    DO JROF=KSTART,KPROF
      PTNDGWH_LAP(JROF,NFLEVG)=-ZDBBC(JROF)
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2B.   COMPUTATION OF UPPER AIR [D (Gw) / Dt]_adiab FOR LGWADV=T
!              ---------------------------------------------------------


IF (LGWADV) THEN

  ! ** Treatment of the Laplacian term, and fill PTNDGW[F,H]_OTH with zeros.

  IF (LVERTFE.AND.LVFE_GW) THEN

    ! * Gw is at full levels, VFE treatment of its equation RHS.

    CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Ba: option not yet coded!')
    !! fill PTNDGWF_LAP.

    !! Additional remarks for future coding:
    !! * Gw and RHS are at full levels.
    !! * This piece of code must be valid for LVFE_DELNHPRE = T and F
    !! * RHS writes RHS1+RHS2
    !! * RHS2 = G/([R/Cp]_l) ([R/Cp]_l - 1) ( [exp((R/Cp) Qcha)]_l - 1 )
    !!   No issue with this quantity which does not involve any integral nor derivative,
    !!   and only uses full level R, Cp, Qcha.
    !! * RHS1 = G/([R/Cp]_l) [ (d Pi ( exp((R/Cp) Qcha) - 1 ))/(d Pi) ]_l
    !!   The way to compute this VFE derivative must be studied (significant differences with the NHEE model).
    !!   We must compute full levels values of (Delta Pi ( exp((R/Cp) Qcha) - 1 ))
    !!   It must be consistent with calculation of full level [Delta Qcha], which depend on LVFE_DELNHPRE.

  ELSE

    IF (.NOT.(PRESENT(PREF).AND.PRESENT(PREH))) &
     & CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Bd: missing optional input arguments!')
    IF (.NOT.(PRESENT(PTNDGWH_LAP).AND.PRESENT(PTNDGWH_OTH))) &
     & CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Be: missing optional output arguments!')

    ! * Half levels 1 to nflevg-1.
    IF(LVERTFE .AND. .NOT.LVFE_ECMWF .AND. LVFE_DELNHPRE )THEN

      CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 2Bf: option not yet coded!')
      !! fill PTNDGWH_LAP there.

      !! Additional remarks for future coding:
      !! * Is this a particuliar relevant case in NHQE??? (this is one in NHEE)
      !! * Gw and RHS are at half levels.
      !! * RHS writes RHS1+RHS2
      !! * RHS2 = G/([R/Cp]_lh) ([R/Cp]_lh - 1) ( [exp((R/Cp) Qcha)]_lh - 1 )
      !!   Is there a specific way to compute [exp((R/Cp) Qcha)]_lh in this case?
      !! * RHS1 = G/([R/Cp]_lh) [ (d Pi ( exp((R/Cp) Qcha) - 1 ))/(d Pi) ]_lh
      !!   Is there a particuliar treatment of this term in this case?

    ELSE

      ! * Gw is at half level 1, VFD treatment of its equation RHS.
      DO JROF=KSTART,KPROF
        ZDELPREHYDH(JROF)=PREF(JROF,2)/PLNPR(JROF,1)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2))
        PTNDGWH_LAP(JROF,1)=ZRG2*( &
         & (PREF(JROF,2)*(PEQCHAF(JROF,2)-1.0_JPRB)-PREF(JROF,1)*(PEQCHAF(JROF,1)-1.0_JPRB)) &
         & /ZDELPREHYDH(JROF) &
         & + (PKAPH(JROF,1)-1.0_JPRB)*(PEQCHAH(JROF,1)-1.0_JPRB) &
         & )/PKAPH(JROF,1)
        PTNDGWH_OTH(JROF,1)=0.0_JPRB
      ENDDO

      ! * Gw is at half levels 2 to NFLEVG-1, VFD treatment of its equation RHS.
      DO JLEV=2,NFLEVG-1
        DO JROF=KSTART,KPROF
          ZDELPREHYDH(JROF)=PREF(JROF,JLEV+1)-PREF(JROF,JLEV)
          PTNDGWH_LAP(JROF,JLEV)=ZRG2*( &
           & (PREF(JROF,JLEV+1)*(PEQCHAF(JROF,JLEV+1)-1.0_JPRB)-PREF(JROF,JLEV)*(PEQCHAF(JROF,JLEV)-1.0_JPRB)) &
           & /ZDELPREHYDH(JROF) &
           & + (PKAPH(JROF,JLEV)-1.0_JPRB)*(PEQCHAH(JROF,JLEV)-1.0_JPRB) &
           & )/PKAPH(JROF,JLEV)
          PTNDGWH_OTH(JROF,JLEV)=0.0_JPRB
        ENDDO
      ENDDO

    ENDIF

    ! * Top of the model: Qcha_top is assumed to be equal to zero.
    DO JROF=KSTART,KPROF
      ZZ_10=PEQCHAF(JROF,1)-1.0_JPRB
      ZZ_20=PEQCHAF(JROF,2)-1.0_JPRB
      ZDELPREHYDH1=PREF(JROF,2)/PLNPR(JROF,1)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2))
      ZDELPREHYDH(JROF)=PREF(JROF,1)*ZDELPREHYDH1/(PREF(JROF,2)-PREF(JROF,1))
      ZE_05=(PALPH(JROF,1)*PREF(JROF,2)-PREF(JROF,1)*(PALPH(JROF,2)-PLNPR(JROF,2)))/ZDELPREHYDH1
      ZZ_05=(1.0_JPRB-ZE_05)*ZZ_20+ZE_05*ZZ_10
      PTNDGWH_LAP(JROF,0)=ZRG2*( &
       & (PREF(JROF,1)*ZZ_10)/ZDELPREHYDH(JROF) + (PKAPH(JROF,0)-1.0_JPRB)*ZZ_05 &
       & )/PKAPH(JROF,0)
      PTNDGWH_OTH(JROF,0)=0.0_JPRB
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    FILL PDBBC
!              ----------

IF (.NOT.LGWADV) THEN
  IF (.NOT.(PRESENT(PDBBC))) CALL ABOR1(' GNHQE_TNDLAGADIAB_GW 3a: missing optional output arguments!')
  PDBBC(KSTART:KPROF)=ZDBBC(KSTART:KPROF)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNHQE_TNDLAGADIAB_GW',1,ZHOOK_HANDLE)
END SUBROUTINE GNHQE_TNDLAGADIAB_GW
