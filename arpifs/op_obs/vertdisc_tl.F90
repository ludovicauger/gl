!  Differentiation of vertdisc in forward (tangent) mode:
!   variations  of output variables: piz phasel ptaer_vert
!   with respect to input variables: ptaer_vertin phasel_in piz_in

SUBROUTINE VERTDISC_TL(PWL, PTRAY550_VERTIN, PTAER_VERTIN, PTAER_VERTIND, &
&  PHASEL_IN, PHASEL_IND, PIZ_IN, PIZ_IND, PTAER_VERT, PTAER_VERTD, &
&  PTRAY_VERT, PHASEL, PHASELD, PIZ, PIZD)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  USE RT6SVALUES, ONLY: KNBMU, KNT, KWL, IDIV, PWL550, KLEV, KLON


  IMPLICIT NONE

! LOOP ON KLON
! LOOP ON WAVELENGTHS
!****VERTDISC*** ROUTINE THAT DISCRETICES THE VERTICAL INTO ISO-OPTICAL
!                DEPTH LAYERS. THIS IS DONE WITH RESPECT TO THE TOTAL 
!                OPTICAL DEPTH.
! The difference of this version with respect to the original one is that this one keeps
! the same values for the first layer (TOA) as the original profiles. It uses the rest 
! of the layers for the discretisation.

!    N.HUNEEUS ,  LOA 

!     INTERFACE
!     ---------
! VERTDISC IS CALLED IN THE MAIN ROUTINE 6S_GEMS

!     INPUTS
!     ------
! PWL(KWL)                     : Wavelengths at which the calculations are done (m).
! PTRAY550_VERTIN(KLON,KLEV)   : Molecular optical thickness profile at 0.55e-6 m.
! PTAER_VERTIN(KLON,KLEV,KWL)  : Aerosol optical thickness profile.
! PHASEL_IN(KLON,KLEV,KWL,KMU) : Aerosol phase function profile.
! PIZ_IN(KLON,KLEV,KWL)        : Aerosol single scattering albedo profile.

!     OUTPUTS
!     -------
! PTAER_VERT(KLON,KNT,KWL)     : Aerosol optical thickness profile.
! PTRAY_VERT(KLON,KNT,KWL)     : Molecular optical thickness profile
! PHASEL(KLON,KLEV,KWL,KMU)    : Aerosol phase function profile.
! PIZ(KLON,KLEV,KWL)           : Aerosol single scattering albedo profile.


!     EXTERNALS.
!     ----------

!     MODIFICATIONS.
!     -------------

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------
!--------------------------------------------------------------------------------------
  REAL(KIND=JPRB), INTENT(IN) :: PWL(KWL)
  REAL(KIND=JPRB), INTENT(IN) :: PTRAY550_VERTIN(KLON, 0:KLEV), &
&  PTAER_VERTIN(KLON, 0:KLEV, KWL)
  REAL(KIND=JPRB), INTENT(IN) :: PTAER_VERTIND(KLON, 0:KLEV, KWL)
  REAL(KIND=JPRB), INTENT(IN) :: PHASEL_IN(KLON, 0:KLEV, KWL, KNBMU), &
&  PIZ_IN(KLON, 0:KLEV, KWL)
  REAL(KIND=JPRB), INTENT(IN) :: PHASEL_IND(KLON, 0:KLEV, KWL, KNBMU), &
&  PIZ_IND(KLON, 0:KLEV, KWL)
  REAL(KIND=JPRB), INTENT(OUT) :: PTAER_VERT(KLON, 0:KNT, KWL), &
&  PTRAY_VERT(KLON, 0:KNT, KWL)
  REAL(KIND=JPRB), INTENT(OUT) :: PTAER_VERTD(KLON, 0:KNT, KWL)
  REAL(KIND=JPRB), INTENT(OUT) :: PHASEL(KLON, 0:KNT, KWL, KNBMU), PIZ(&
&  KLON, 0:KNT, KWL)
  REAL(KIND=JPRB), INTENT(OUT) :: PHASELD(KLON, 0:KNT, KWL, KNBMU), &
&  PIZD(KLON, 0:KNT, KWL)
! LOCAL VARIABLES
! ---------------
  INTEGER(KIND=JPIM) :: JLEV, JDIV, JLON, JWL, JAUX, JCONT, JMU
  REAL(KIND=JPRB) :: ZTRAY(0:(KLEV+1)*IDIV-1), ZTAER(0:(KLEV+1)*IDIV-1)&
&  , ZTRAY_VERTIN(0:KLEV)
  REAL(KIND=JPRB) :: ZTAERD(0:(KLEV+1)*IDIV-1)
  REAL(KIND=JPRB) :: ZPHA(0:(KLEV+1)*IDIV-1, KNBMU), ZPIZ(0:(KLEV+1)*&
&  IDIV-1)
  REAL(KIND=JPRB) :: ZPHAD(0:(KLEV+1)*IDIV-1, KNBMU), ZPIZD(0:(KLEV+1)*&
&  IDIV-1)
  REAL(KIND=JPRB) :: ZOD_AXIS, ZISO_OD, ZODNEW_AER, ZODNEW_RAY, ZODNEW
  REAL(KIND=JPRB) :: ZODNEW_AERD
  REAL(KIND=JPRB) :: ZOMEGA, ZPHASE(KNBMU)
  REAL(KIND=JPRB) :: ZOMEGAD, ZPHASED(KNBMU)
  REAL(KIND=JPRB) :: Z_PWX1
  REAL(KIND=JPRB) :: Z_PWR1
  INTRINSIC FLOAT

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('VERTDISC_TL',0,ZHOOK_HANDLE)


! INITIALIZATION OF VARIABLES
! ---------------------------
  PTAER_VERTD(:, :, :) = 0._JPRB
  PTAER_VERT(:, :, :) = 0.0
  PTRAY_VERT(:, :, :) = 0.0
  PHASELD(:, :, :, :) = 0._JPRB
  PHASEL(:, :, :, :) = 0.0
  PIZD(:, :, :) = 0._JPRB
  PIZ(:, :, :) = 0.0
  PIZD(1:KLON, 0:KNT, 1:KWL) = 0._JPRB
  PHASELD(1:KLON, 0:KNT, 1:KWL, 1:KNBMU) = 0._JPRB
  PTAER_VERTD(1:KLON, 0:KNT, 1:KWL) = 0._JPRB
  DO JWL=1,KWL
    DO JLON=1,KLON
! JLEV=0 CORRESPONDS TO THE TOP OF THE ATMOPSHERE. THE VARIABLES WITH THE NEW VERTICAL DISCRETIZATION

!  1. MOLECULAR OPTICAL THICKNESS AT DIFFERENT WAVELENGTHS 
!     ----------------------------------------------------

!    print *,'1. MOLECULAR OPTICAL THICKNESS AT DIFFERENT WAVELENGTHS'
      DO JLEV=0,KLEV
        Z_PWX1 = PWL(JWL)/PWL550
        Z_PWR1 = Z_PWX1**(-4)
        ZTRAY_VERTIN(JLEV) = PTRAY550_VERTIN(JLON, JLEV)*Z_PWR1
      ENDDO

! 2. ASIGNING VALUES OF THE FIRST LAYER TO THE NEW VARIABLES
!    -------------------------------------------------------

      PTAER_VERTD(JLON, 0, JWL) = PTAER_VERTIND(JLON, 0, JWL)
      PTAER_VERT(JLON, 0, JWL) = PTAER_VERTIN(JLON, 0, JWL)
      PTRAY_VERT(JLON, 0, JWL) = ZTRAY_VERTIN(0)
      PIZD(JLON, 0, JWL) = PIZ_IND(JLON, 0, JWL)
      PIZ(JLON, 0, JWL) = PIZ_IN(JLON, 0, JWL)
      DO JMU=1,KNBMU
        PHASELD(JLON, 0, JWL, JMU) = PHASEL_IND(JLON, 0, JWL, JMU)
        PHASEL(JLON, 0, JWL, JMU) = PHASEL_IN(JLON, 0, JWL, JMU)
      ENDDO

! JLEV=0 CORRESPONDS TO THE TOP OF THE ATMOPSHERE. THE VARIABLES WITH THE NEW VERTICAL DISCRETIZATION

!  2. CALCULATING ISO-OPTICAL THICKNESS
!     ---------------------------------

      ZOD_AXIS = 0.0
      DO JLEV=1,KLEV
        ZOD_AXIS = ZOD_AXIS + PTAER_VERTIN(JLON, JLEV, JWL) + &
&          ZTRAY_VERTIN(JLEV)
      ENDDO
!    ZISO_OD=ZOD_AXIS/FLOAT(KNT+1)
      ZISO_OD = ZOD_AXIS/FLOAT(KNT)

!  3. SPLITTING OF ORIGINAL LAYERS INTO IDIV LAYERS
!     ---------------------------------------------
!    print *,'2. SPLITTING OF ORIGINAL LAYERS INTO IDIV LAYERS'
      ZTAERD(:) = 0._JPRB
      ZTAER(:) = 0.000000001_JPRB 
      ZTRAY(:) = 0._JPRB
      ZPIZD(:) = 0._JPRB
      ZPIZ(:) = 0.000000001_JPRB
      ZPHAD(:, :) = 0._JPRB
      ZPHA(:, :) = 0.000000001_JPRB
      ZPIZD(0:(KLEV+1)*IDIV-1) = 0._JPRB
      ZPHAD(0:(KLEV+1)*IDIV-1, 1:KNBMU) = 0._JPRB
      ZTAERD(0:(KLEV+1)*IDIV-1) = 0._JPRB
      DO JLEV=1,KLEV
        DO JDIV=1,IDIV
          JAUX = JLEV*IDIV + JDIV
          ZTAERD(JAUX-1) = PTAER_VERTIND(JLON, JLEV, JWL)/IDIV
          ZTAER(JAUX-1) = PTAER_VERTIN(JLON, JLEV, JWL)/IDIV
          ZTRAY(JAUX-1) = ZTRAY_VERTIN(JLEV)/IDIV
          ZPIZD(JAUX-1) = PIZ_IND(JLON, JLEV, JWL)
          ZPIZ(JAUX-1) = PIZ_IN(JLON, JLEV, JWL)
          DO JMU=1,KNBMU
            ZPHAD(JAUX-1, JMU) = PHASEL_IND(JLON, JLEV, JWL, JMU)
            ZPHA(JAUX-1, JMU) = PHASEL_IN(JLON, JLEV, JWL, JMU)
          ENDDO
        ENDDO
      ENDDO

!  4. NEW VERTICAL DISCRETIZATION
!     ---------------------------

!    print *,'3. NEW VERTICAL DISCRETIZATION'
      ZODNEW_AER = 0.0
      ZODNEW_RAY = 0.0
      ZOMEGA = 0.0
      ZPHASED(:) = 0._JPRB
      ZPHASE(:) = 0.0
      JCONT = 1
      ZODNEW_AERD = 0._JPRB
      ZPHASED(1:KNBMU) = 0._JPRB
      ZOMEGAD = 0._JPRB
      DO JLEV=1,IDIV*(KLEV+1)-1
        ZODNEW = ZODNEW_AER + ZODNEW_RAY
        ZODNEW_AERD = ZODNEW_AERD + ZTAERD(JLEV)
        ZODNEW_AER = ZODNEW_AER + ZTAER(JLEV)
        ZODNEW_RAY = ZODNEW_RAY + ZTRAY(JLEV)
        ZOMEGAD = ZOMEGAD + ZTAERD(JLEV)*ZPIZ(JLEV) + ZTAER(JLEV)*ZPIZD(&
&          JLEV)
        ZOMEGA = ZOMEGA + ZTAER(JLEV)*ZPIZ(JLEV)
        DO JMU=1,KNBMU
          ZPHASED(JMU) = ZPHASED(JMU) + ZPHAD(JLEV, JMU)*ZTAER(JLEV)*&
&            ZPIZ(JLEV) + ZPHA(JLEV, JMU)*(ZTAERD(JLEV)*ZPIZ(JLEV)+ZTAER&
&            (JLEV)*ZPIZD(JLEV))
          ZPHASE(JMU) = ZPHASE(JMU) + ZPHA(JLEV, JMU)*ZTAER(JLEV)*ZPIZ(&
&            JLEV)
        ENDDO
        PTAER_VERTD(JLON, JCONT, JWL) = ZODNEW_AERD
        PTAER_VERT(JLON, JCONT, JWL) = ZODNEW_AER
        PTRAY_VERT(JLON, JCONT, JWL) = ZODNEW_RAY
        PIZD(JLON, JCONT, JWL) = (ZOMEGAD*ZODNEW_AER-ZOMEGA*ZODNEW_AERD)&
&          /ZODNEW_AER**2
        PIZ(JLON, JCONT, JWL) = ZOMEGA/ZODNEW_AER
        DO JMU=1,KNBMU
           PHASELD(JLON, JCONT, JWL, JMU) = (ZPHASED(JMU)*ZOMEGA-ZPHASE(&
&             JMU)*ZOMEGAD)/ZOMEGA**2
           PHASEL(JLON, JCONT, JWL, JMU) = ZPHASE(JMU)/ZOMEGA
        ENDDO
        IF (ZODNEW + ZTAER(JLEV) + ZTRAY(JLEV)  >   ZISO_OD) THEN
! Starting new layer   
          ZODNEW_AER = 0.0
          ZODNEW_RAY = 0.0
          ZOMEGA = 0.0
          ZPHASED(:) = 0._JPRB
          ZPHASE(:) = 0.0
          JCONT = JCONT + 1
          ZODNEW_AERD = 0._JPRB
          ZPHASED(1:KNBMU) = 0._JPRB
          ZOMEGAD = 0._JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

 IF (LHOOK) CALL DR_HOOK('VERTDISC_TL',1,ZHOOK_HANDLE)
END SUBROUTINE VERTDISC_TL
