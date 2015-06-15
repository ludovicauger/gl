SUBROUTINE M7_COASET &
  & (KIDIA , KFDIA, KLON , KLEV, &
  &  PAERNL, PTP1 , PAPP1, PM6RP, PRHOP, &
  &  PCOM )
  !
  ! *m7_coaset*  calculates the coagulation kernels between the modes
  !
  ! Authors:
  ! ---------
  ! J. Wilson  and E. Vignati, JRC/EI (original source)                09/2000
  ! P. Stier, MPI                     (f90-version, changes, comments)    2001 
  !
  ! Modifications:
  ! --------------
  ! Philip Stier, MPI                             2001
  !
  ! Purpose
  ! ---------
  ! This routine calculates the coaglation kernels between particles
  ! with the count median radii of the three modes.
  ! Coagulation allowed between the following modes:
  ! soluble modes:   1+1=1, 2+2=2, 1+2=2, 1+3=3, 1+4=4, 2+3=3, 2+4=4
  ! insoluble modes: 2i+2i=2i
  ! mixed modes:     1+2i=2, 1+4i=4, 2+2i=2, 2+4i=4, 3+2i=3, 4+2i=4
  !
  ! Interface:
  ! -----------
  ! *m7_coaset* is called from *m7_dnum*
  !
  ! Externals:
  ! -----------
  ! none
  !
  ! Reference:
  ! -----------
  ! The calculations are based on:
  ! Fuchs, N.A. (1964). The Mechanics of Aerosols. Pergamon Press. Oxford. 
  ! (Chapter VII, Section 49)
  !
  !  Warning:
  !  --------
  !  For optimization purposes currently only "physically reasonable" elements of the
  !  coagulation kernel pcom are calculated in m7_concoag. These elements are specified
  !  in the matrix locoagmask in mo_aero_m7. Check carefully and adapt locoagmask 
  !  accordingly  before changes in the code below.
  !
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7,ONLY : BK, NMOD, LOCOAGMASK
USE YOMCST    ,ONLY : RPI
  !
  IMPLICIT NONE
  !
!--- Parameter list:
!
!- Inputs
!  ------
!  paernl            = aerosol number for each mode [cm-3]
!  ptp1              = atmospheric temperature at time t+1 [K]
!  papp1             = atmospheric pressure at time t+1 [Pa]
!  pm6rp             = mean mode actual radius (wet radius for soluble modes 
!                      and dry radius for insoluble modes) [cm]
!  prhop             = mean mode particle density [g cm-3]

!- Outputs
!  -------
!  pcom(:,:,jm1,jm2) = Coagulation coefficient for modes jm1 and jm2 []

  !
  !--- List of local variables:
  !
  ! zwlc              = mean free pathlength []
  ! zairvisc          = air viscosity []
  ! zrpav             = average radius of the two interacting modes
  ! zpvx              = volume of the xth interacting mode
  ! zpmx              = mass of the xth interacting mode
  !
  ! zrknudx           = knudsen number of the xth interacting mode
  ! zpd2x             = particle diffusion of the xth interacting mode
  !
  !--- Parameters:
  !
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: PTP1(KLON ,KLEV),          PAPP1(KLON ,KLEV)

REAL(KIND=JPRB),INTENT(OUT):: PM6RP(KLON ,KLEV,NMOD),    PRHOP(KLON ,KLEV,NMOD),                 &
  &                           PAERNL(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(OUT):: PCOM(KLON ,KLEV,NMOD,NMOD)

  !--- Local variables:
  
INTEGER(KIND=JPIM) :: JM2, JM1, JL, JK
  !
REAL(KIND=JPRB) :: ZPBYONE,     ZWLC,        ZAIRVISC,    ZBTKETC,   &
  &                ZRPVM1,      ZRPVM2,      ZRPAV,       ZPV1,      &
  &                ZPM1,        ZCV21,       ZPV2,        ZPM2,      &
  &                ZCV22,       ZCV2AV,      ZRKNUD1,     ZRKNUD2,   &
  &                ZE1,         ZE2,         ZPD21,       ZPD22,     &
  &                ZPDAV,       ZXD1,        ZH21,        ZXD2,      &
  &                ZH22,        ZH2AV,       ZCOC,        ZHU1,      &
  &                ZHU2,        ZHU,         ZSQRT2

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_COASET',0,ZHOOK_HANDLE)

ZSQRT2=SQRT(2._JPRB)

  !--- 1) Calculation of the coagulation coefficient: ---------------------------
  !
  DO JM2=1,NMOD
     DO JM1=JM2,NMOD

        IF (LOCOAGMASK(JM1,JM2)) THEN

        DO JK=1,KLEV
           DO JL=KIDIA,KFDIA
             IF (PAERNL(JL,JK,JM1) > 1.E-10_JPRB .AND. PAERNL(JL,JK,JM2) > 1.E-10_JPRB .AND. &
               &  PM6RP(JL,JK,JM1)  > 1.E-10_JPRB .AND. PM6RP(JL,JK,JM2)  > 1.E-10_JPRB .AND. &
               &  PRHOP(JL,JK,JM1)  > 1.E-10_JPRB .AND. PRHOP(JL,JK,JM2)  > 1.E-10_JPRB        ) THEN        
           
                 !--- 1.1) Calculate ambient properties:

                 !--- Mean free pathlength ? (from Knudsen Number below):
                 !    Parametrisation?
                 ZPBYONE=1000.0_JPRB / (PAPP1(JL,JK)/100.0_JPRB)
                 ZWLC=6.6E-6_JPRB * PTP1(JL,JK) / 293.15_JPRB * ZPBYONE

                 !--- Viscosity:
                 ZAIRVISC=1.827E-4_JPRB * (PTP1(JL,JK) / 291.15_JPRB)**0.74_JPRB

                 !--- 
                 ZBTKETC=BK * PTP1(JL,JK) / 6.0_JPRB / RPI / ZAIRVISC

                 !--- Count median radii of the respective modes:
                 ZRPVM1=PM6RP(JL,JK,JM1)
                 ZRPVM2=PM6RP(JL,JK,JM2)

                 !--- Average radius of the modes:
                 ZRPAV=(ZRPVM1 + ZRPVM2) / 2.0_JPRB

                 !--- Volume and mass of mode jm1:
                 ZPV1=4.0_JPRB / 3.0_JPRB * RPI * ZRPVM1**3.0_JPRB
                 ZPM1=ZPV1 * PRHOP(JL,JK,JM1)

                 !--- Squared mean particle velocity of mode jm1:
                 ZCV21=8.0_JPRB * BK * PTP1(JL,JK) / (RPI * ZPM1)

                 !--- Volume and mass of particles in mode jm2:
                 ZPV2=4.0_JPRB / 3.0_JPRB * RPI * ZRPVM2**3.0_JPRB
                 ZPM2=ZPV2 * PRHOP(JL,JK,JM2)

                 !--- Squared mean particle velocity of mode jm2:
                 ZCV22=8.0_JPRB * BK * PTP1(JL,JK) / (RPI * ZPM2)

                 !--- Fuchs: G_r (below Eq. 49.27):
                 ZCV2AV=SQRT(ZCV21 + ZCV22)

                 !--- Knudsen numbers of the modes:
                 !@@@ Check: is zwlc mean free path then zrknud=zwlc/zrpvm!
                 ZRKNUD1=ZWLC/ZRPVM1/2.0_JPRB
                 ZRKNUD2=ZWLC/ZRPVM2/2.0_JPRB

                 !--- Diffusivities of the respective modes:
                 !    !@@@ Parameterisation?
                 ZE1=EXP(-0.43_JPRB/ZRKNUD1)
                 ZE2=EXP(-0.43_JPRB/ZRKNUD2)
                 ZPD21=ZBTKETC * (1.0_JPRB + ZRKNUD1*2.492_JPRB + ZRKNUD1*0.84_JPRB*ZE1) / ZRPVM1
                 ZPD22=ZBTKETC * (1.0_JPRB + ZRKNUD2*2.492_JPRB + ZRKNUD1*0.84_JPRB*ZE2) / ZRPVM2

                 !--- Average diffusivity of the modes:
                 ZPDAV=(ZPD21 + ZPD22) / 2.0_JPRB

                 !--- Average mean free path of particles in jm1:
                 ZXD1=8.0_JPRB * ZPD21 / (RPI*SQRT(ZCV21))

                 !--- Mean distance from surface after mean free path (Eq. 49.13):
                 ZH21=(((2.0_JPRB*ZRPVM1 + ZXD1)**3.0_JPRB -                        &
                   &   (4.0_JPRB*ZRPVM1*ZRPVM1 + ZXD1*ZXD1)**1.5_JPRB) /            &
                   &   (6.0_JPRB*ZRPVM1*ZXD1) - 2._JPRB*ZRPVM1           ) * ZSQRT2

                 !--- Average mean free path of particles in jm2:
                 ZXD2=8.0_JPRB * ZPD22 / (RPI*SQRT(ZCV22))

                 !--- Mean distance from surface after mean free path (Eq. 49.13):

                 ZH22=(((2.0_JPRB*ZRPVM2 + ZXD2)**3.0_JPRB -                        &
                   &   (4.0_JPRB*ZRPVM2*ZRPVM2 + ZXD2*ZXD2)**1.5_JPRB) /            &
                   &   (6.0_JPRB*ZRPVM2*ZXD2) - 2._JPRB*ZRPVM2           ) * ZSQRT2

                 !--- Fuchs: delta_r !@@@ (why division by zsqrt2?)
                 ZH2AV=SQRT(ZH21*ZH21 + ZH22*ZH22) / ZSQRT2
                 
                 !--- 1.2) Calculation of the coagulation coefficient pcom (Eq. 49.26):
                 !         Factor 16 instead factor 8 as in Fuchs as his formulation
                 !         applies for the inter-modal coagulation. This is taken into
                 !         account in the assignment of the inter-modal coagulation
                 !         coefficient.

                 ZCOC=16.0_JPRB * RPI * ZPDAV * ZRPAV

                 !--- Calculation of beta=1/zhu (Eq. 49.27):
                 ZHU1=4.0_JPRB * ZPDAV / (ZCV2AV * ZRPAV)
                 ZHU2=ZRPAV / (ZRPAV + ZH2AV /2.0_JPRB)
                 ZHU=ZHU1 +  ZHU2

                 !--- Coagulation coefficient following (Eq.49.26):
                 PCOM(JL,JK,JM1,JM2)=ZCOC / ZHU

              ELSE
                 PCOM(JL,JK,JM1,JM2)=0._JPRB
              ENDIF

              !--- 2) Mirror the coagulation matrix (symmetric): -----------------

              PCOM(JL,JK,JM2,JM1)=PCOM(JL,JK,JM1,JM2)

           ENDDO
        ENDDO

        ELSE

           PCOM(KIDIA:KFDIA,:,JM1,JM2)=0._JPRB

        ENDIF ! locoagmask

     ENDDO
  ENDDO

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_COASET',1,ZHOOK_HANDLE)
END SUBROUTINE M7_COASET
