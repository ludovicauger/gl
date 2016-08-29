SUBROUTINE M7_AVERAGEPROPERTIES &
  &( KIDIA , KFDIA , KLON, KLEV, &
  &  PAERNL, PAERML, &
  &  PTTN  , PM6RP , PRHOP)
  !
  !  Author:
  !  --------
  !  E. Vignati, JRC/EI (original source)                10/2000
  !  P. Stier, MPI      (f90-version, changes, comments)    2001

  !  JJMorcrette  20100115  Adaptation to ECMWF-IFS
  !
  !  Purpose:                                                           
  !  ---------                                                           
  !  Calculation of the mean particle mass (pttn).
  !     [molecules cm-3] for the sulphate mass
  !     [ug m-3] for the other compounds
  !
  !  Calculation of the (dry) radius and the density 
  !  of the particles of the insoluble modes.
  !
  !  Interface:
  !  ----------
  !  m7_averageproperties is called from m7
  !
  !  Externals:
  !  ----------
  !  none
  !
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YO_AERO_M7, ONLY : DBC,    DOC,     DDUST,           &  
                     & CRITN,  RAM2CMR, NMOD,   NAERMOD, &
                     & IBCKS,  IBCAS,   IBCCS,  IBCKI,   &
                     & IOCKS,  IOCAS,   IOCCS,  IOCKI,   &
                     & ISSAS,  ISSCS,                    &
                     & IDUAS,  IDUCS,   IDUAI,  IDUCI,   &
                     & IAITI,  IACCI,   ICOAI,           &
                     & NSOL

USE YOMCST    ,ONLY : RPI

  IMPLICIT NONE
  ! 
  !--- Parameter list:
  !
  ! paerml(klon ,klev,naermod) = total aerosol mass for each compound 
  !                             [molec. cm-3 for sulfate and ug m-3 for others]
  ! paernl(klon ,klev,nmod)    = aerosol number for each mode [cm-3]
  ! pttn(klon ,klev,naermod)   = average mass for single compound in each mode 
  !                             [in molec. for sulphate and in ug for others]
  ! pm6rp(klon ,klev,nmod)     = mean mode actual radius (wet radius for soluble
  !                             modes and dry radius for insoluble modes) [cm]
  ! prhop(klon ,klev,nmod)     = mean mode particle density [g cm-3]
  !
  !--- Local variables:
  !
  ! zinsvol                   = average volume for single particle in the 
  !                             insolulbe mode [cm3]
  ! zinsmas                   = average mass for single particle in the 
  !                             insolulbe mode [g]

  !--- Parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)  :: PAERML(KLON ,KLEV,NAERMOD), PAERNL(KLON ,KLEV,NMOD)
  
REAL(KIND=JPRB),INTENT(OUT) :: PTTN(KLON ,KLEV,NAERMOD),   PM6RP(KLON ,KLEV,NMOD),  & 
                             & PRHOP(KLON ,KLEV,NMOD)
  
  !--- Local variables:

INTEGER(KIND=JPIM) :: JMOD,         JK,          JL
  
REAL(KIND=JPRB) :: ZINSVOL,      ZINSMAS,     ZEPS

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_AVERAGEPROPERTIES',0,ZHOOK_HANDLE)

  !--- 0) Initialization:

!!  zeps=EPSILON(1.0_JPRB)
!  zeps=100._JPRB*TINY(1.0_JPRB)
  ZEPS=1.E-32_JPRB

  !--- 1) Calculate mean particle masses at start of timestep: ---------------------------
  !
  !       To be able to compute a intra-modal coagulation coefficient for the nucleation
  !       mode for the case of no pre-existing particles but coagulation of freshly formed
  !       particles during the timestep, pttn is set to the mass of the critical cluster
  !       for this case. This allows to calculate an ambient radius of the 
  !       freshly formed particles and subsequently the calculation of the coagulation 
  !       coefficient. This mass is "virtual" as it is not added to the mode but used 
  !       only for the described computation of the coagulation coefficient. 
  !       !@@@ Check whether this is always fulfilled. 
  
  DO JMOD=1,NSOL
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
           IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,JMOD)  >  1.E-15_JPRB) THEN

              PTTN(JL,JK,JMOD)=PAERML(JL,JK,JMOD)/PAERNL(JL,JK,JMOD)

           ELSEIF (JMOD == 1 .AND. PAERNL(JL,JK,JMOD) <= 1.E-10_JPRB .AND. PAERML(JL,JK,JMOD) <= 1.E-15_JPRB) THEN

              PTTN(JL,JK,JMOD)=CRITN

           ENDIF
        ENDDO
     ENDDO
  ENDDO
  !
  !--- 3) Calculation of the mean mass pttn [ug] for each compound in the modes: ---------
  !       [Factor 1.E-6 to convert(ug m-3)/cm-3 into ug]
  !
  DO JMOD=2,NMOD
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
           IF (JMOD == 2) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IBCKS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IBCKS)=PAERML(JL,JK,IBCKS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IBCKS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IOCKS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IOCKS)=PAERML(JL,JK,IOCKS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IOCKS)=0._JPRB
              ENDIF
           ENDIF
           IF (JMOD == 3) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IBCAS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IBCAS)=PAERML(JL,JK,IBCAS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IBCAS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IOCAS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IOCAS)=PAERML(JL,JK,IOCAS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IOCAS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,ISSAS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,ISSAS)=PAERML(JL,JK,ISSAS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,ISSAS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IDUAS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IDUAS)=PAERML(JL,JK,IDUAS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IDUAS)=0._JPRB
              ENDIF
           ENDIF
           IF (JMOD == 4) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IBCCS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IBCCS)=PAERML(JL,JK,IBCCS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IBCCS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IOCCS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IOCCS)=PAERML(JL,JK,IOCCS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IOCCS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,ISSCS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,ISSCS)=PAERML(JL,JK,ISSCS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,ISSCS)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IDUCS)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IDUCS)=PAERML(JL,JK,IDUCS)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IDUCS)=0._JPRB
              ENDIF
           ENDIF
           IF (JMOD == 5) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IBCKI)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IBCKI)=PAERML(JL,JK,IBCKI)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IBCKI)=0._JPRB
              ENDIF
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IOCKI)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IOCKI)=PAERML(JL,JK,IOCKI)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IOCKI)=0._JPRB
              ENDIF
           ENDIF
           IF (JMOD == 6) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IDUAI)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IDUAI)=PAERML(JL,JK,IDUAI)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IDUAI)=0._JPRB
              ENDIF
           ENDIF
           !
           IF (JMOD == 7) THEN
              IF (PAERNL(JL,JK,JMOD)  >  1.E-10_JPRB .AND. PAERML(JL,JK,IDUCI)  >  1.E-15_JPRB) THEN
                 PTTN(JL,JK,IDUCI)=PAERML(JL,JK,IDUCI)/PAERNL(JL,JK,JMOD)*1.E-6_JPRB
              ELSE
                 PTTN(JL,JK,IDUCI)=0._JPRB
              ENDIF
           ENDIF
        ENDDO
     ENDDO
  ENDDO

  !
  !--- 4) Calculate count median radii for lognormal distribution from -------------------
  !       mass for insoluble modes:

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        !--- 4.1) Aitken mode insoluble:

        ZINSMAS=1.E-6_JPRB*(PTTN(JL,JK,IBCKI)+PTTN(JL,JK,IOCKI))
        ZINSVOL=1.E-6_JPRB*(PTTN(JL,JK,IBCKI)/DBC+PTTN(JL,JK,IOCKI)/DOC)
        IF (ZINSVOL > ZEPS) THEN
           PRHOP(JL,JK,IAITI)=ZINSMAS/ZINSVOL
           PM6RP(JL,JK,IAITI)=(0.75_JPRB/RPI*1.E-6_JPRB* &
                            &  (PTTN(JL,JK,IBCKI)/DBC+PTTN(JL,JK,IOCKI)/DOC))**(1._JPRB/3._JPRB)*RAM2CMR(IAITI)
        ELSE
           PRHOP(JL,JK,IAITI)=0._JPRB
           PM6RP(JL,JK,IAITI)=0._JPRB
        ENDIF

        !--- 4.2) Accumulation mode insoluble:

        IF (PTTN(JL,JK,IDUAI) > ZEPS) THEN 
           PRHOP(JL,JK,IACCI)=DDUST
           PM6RP(JL,JK,IACCI)=(0.75_JPRB/RPI*1.E-6_JPRB*PTTN(JL,JK,IDUAI)/DDUST)**(1._JPRB/3._JPRB)*RAM2CMR(IACCI)
        ELSE
           PRHOP(JL,JK,IACCI)=0._JPRB
           PM6RP(JL,JK,IACCI)=0._JPRB  
        ENDIF

        !--- 4.3) Coarse mode insoluble:

        IF (PTTN(JL,JK,IDUCI) > ZEPS) THEN
           PRHOP(JL,JK,ICOAI)=DDUST
           PM6RP(JL,JK,ICOAI)=(0.75_JPRB/RPI*1.E-6_JPRB*PTTN(JL,JK,IDUCI)/DDUST)**(1._JPRB/3._JPRB)*RAM2CMR(ICOAI)
        ELSE
           PRHOP(JL,JK,ICOAI)=0._JPRB
           PM6RP(JL,JK,ICOAI)=0._JPRB
        ENDIF

     ENDDO
  ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_AVERAGEPROPERTIES',1,ZHOOK_HANDLE)
END SUBROUTINE M7_AVERAGEPROPERTIES
