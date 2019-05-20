SUBROUTINE MICRO2RAD( &
!  Input arguments:
 & KIDIA, KFDIA, KLON, KLEV, LOCND2,&
 & PSEA, PRHO, PT, PF, PZ, PWFRC, PIFRC, PIFR,  &
 & PQ, PQCM, PQRM, PQIM, PQSM, PQGM,&
!  Output arguments:
 & PNC, PNR, PNI, PNS, PNG,&
 & PERC, PERR, PERI, PERS, PERG)

!!    PURPOSE
!!    -------
!!    The purpose of this routine is to compute the number concentration
!!    and effective radius of non vapour water spices. (Hail currently excluded)
!!**  METHOD
!!    ------
!!    The computation of the number concentration of 
!!    cloud ice and cloud liquid follows what is currently (=2017) 
!!    in rain_ice.F90. The other vapour water species is calculated using the
!!    constants set in ini_rain_ice.F90
!!    EXTERNAL
!!    --------
!!      None
!!    AUTHOR
!!    ------
!!    K.I.Ivarsson     *Swedish Meteorological and Hydrological Institute*
!!    Original    01/06/17

USE PARKIND1, ONLY : JPRB,JPIM
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE MODD_CST
USE MODD_RAIN_ICE_DESCR
USE MODD_RAIN_ICE_PARAM
USE MODI_TIWMX
USE MODD_TIWMX

IMPLICIT NONE


INTEGER(KIND=JPIM),INTENT(IN)    :: KLON,KLEV,KIDIA,KFDIA
INTEGER(KIND=JPIM)               :: JLON,JLEV
LOGICAL, INTENT(IN)    :: LOCND2  ! Logical switch to separate liquid and ice
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSEA(KLON,1)    ! surface sea fraction
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRHO(KLON,1,KLEV) ! Air density kg/m3
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)   ! air temperature K
REAL(KIND=JPRB)   ,INTENT(IN)    :: PF(KLON,KLEV)   ! pressure at full levels Pa
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ(KLON,1,KLEV) ! height at full levels m
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWFRC(KLON,1,KLEV)! water supersaturated 
                                                    ! fraction of grid box 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIFRC(KLON,1,KLEV)! ice supersaturated 
                                                    ! fraction of grid box
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIFR(KLON,1,KLEV) ! Ratio cloud ice moist 
                                                    ! part to dry part  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV)   ! specific humidity
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCM(KLON,KLEV) ! specific cloud water
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQRM(KLON,KLEV) ! specific rain
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIM(KLON,KLEV) ! specific cloud ice
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSM(KLON,KLEV) ! specific snow
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQGM(KLON,KLEV) ! specific graupel

! output number conentation m-3 : 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNC(KLON,KLEV)  ! cloud water
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNR(KLON,KLEV)  ! rain
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNI(KLON,KLEV)  ! cloud ice
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNS(KLON,KLEV)  ! snow
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNG(KLON,KLEV)  ! graupel
! output effective radius m : 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERC(KLON,KLEV) ! cloud water
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERR(KLON,KLEV) ! rain
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERI(KLON,KLEV) ! cloud ice
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERS(KLON,KLEV) ! snow
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PERG(KLON,KLEV) ! graupel

REAL(KIND=JPRB) ZZW, ZSSI,ZESW,ZUSW,ZQCM,ZQIM ! Working variables 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MICRO2RAD',0,ZHOOK_HANDLE)

! 1:Cloud liquid water: Currently town information is missing since surfex is
! called later in apl_arome

! 1.1 Number concentration:

PNC=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
      PNC(JLON,JLEV)= PSEA(JLON,1)*XCONC_SEA+(1.-PSEA(JLON,1))*XCONC_LAND
   ENDDO
ENDDO

! 1.2 Effective radius: (Assume spheres)
PERC=0.

DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
      ZQCM=PQCM(JLON,JLEV)/MAX(0.01,PWFRC(JLON,1,JLEV))
      IF( PSEA(JLON,1) > 0.5 .AND. ZQCM> 1.0E-15 ) THEN ! Sea
         PERC(JLON,JLEV)= XGEFFCS* &
              & (PRHO(JLON,1,JLEV)*ZQCM/PNC(JLON,JLEV))**(-XLBEXCLS)
      ENDIF
      IF( PSEA(JLON,1) <= 0.5 .AND. ZQCM> 1.0E-15 ) THEN ! Land 
         PERC(JLON,JLEV)= XGEFFCL* &
              & (PRHO(JLON,1,JLEV)*ZQCM/PNC(JLON,JLEV))**(-XLBEXCLS)
      ENDIF
   ENDDO
ENDDO


! 2:Rain:

! 2.1 Number concentration:

PNR=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
       IF(PQRM(JLON,JLEV)>1.0E-15) PNR(JLON,JLEV)=XLBNR*&
        & (PRHO(JLON,1,JLEV)*PQRM(JLON,JLEV))**XREXP
   ENDDO
ENDDO

! 2.2 Effective radius: (Assume spheres)
PERR=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA

      IF(PQRM(JLON,JLEV)>1.0E-15) PERR(JLON,JLEV)= XGEFFR* &
           & (PRHO(JLON,1,JLEV)*PQRM(JLON,JLEV))**(-XLBEXR)
   ENDDO
ENDDO

! 3:cloud ice:

! 3.1 Number concentration:

PNI = 0.
IF(LOCND2)THEN
   DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA 
        IF(PT(JLON,JLEV) <= XTT .AND. PQIM(JLON,JLEV) > 0.)THEN 
           ZSSI = PQ(JLON,JLEV)*( PF(JLON,JLEV) - ESATI(PT(JLON,JLEV)) ) /&
              & ( XEPSILO * ESATI(PT(JLON,JLEV)) ) - 1.0
           PNI(JLON,JLEV) = REDIN(PT(JLON,JLEV))* &
              &MAX(0.1,((20000.- MIN(20000.,PZ(JLON,1,JLEV)))/20000.)**4) &
              &*AM3(PT(JLON,JLEV))*(0.0001 + 0.9999*PIFRC(JLON,1,JLEV))
           PNI(JLON,JLEV) = MIN(  PNI(JLON,JLEV),50.E3 )
        ENDIF
      ENDDO
   ENDDO
ELSE
   DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA
         IF(PT(JLON,JLEV) <= XTT .AND. PQIM(JLON,JLEV) > 0.)THEN
            ZZW = &
             &EXP( XALPI - XBETAI/PT(JLON,JLEV) - XGAMI*LOG(PT(JLON,JLEV)))
            ZSSI = PQ(JLON,JLEV)*(PF(JLON,JLEV) - ZZW) / (XEPSILO * ZZW) - 1.0
            ZESW = &
             &EXP( XALPW - XBETAW/PT(JLON,JLEV) - XGAMW*LOG(PT(JLON,JLEV)))
            ! es_w
            ZUSW = MIN(PF(JLON,JLEV)/2.,ZESW)  ! safety limitation   es_w
            ZUSW = ( ZUSW/ZZW )*(PF(JLON,JLEV) -ZZW)/(PF(JLON,JLEV)-ZUSW) - 1.0
                          ! Supersaturation of saturated water vapor over ice
            IF( (PT(JLON,JLEV)<XTT-5.0) .AND. (ZSSI > 0.0) ) THEN
               PNI(JLON,JLEV) = XNU20 * EXP( XALPHA2*ZSSI - XBETA2 )
            ENDIF

            IF((PT(JLON,JLEV)<=XTT-2.0) .AND. &
                 & (PT(JLON,JLEV)>=XTT-5.0) .AND. (ZSSI>0.0) )THEN
               PNI(JLON,JLEV) = MAX( XNU20 * EXP( -XBETA2 ),XNU10 * &
                    &EXP( -XBETA1*(PT(JLON,JLEV)-XTT) ) * &
                    &( ZSSI/ZUSW )**XALPHA1 )
            ENDIF
            PNI(JLON,JLEV) = MIN(  PNI(JLON,JLEV),50.E3 )
         ENDIF
      ENDDO
   ENDDO
ENDIF

! 3.2 Effective radius: (Assume plates)

PERI=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA

      IF(PNI(JLON,JLEV)>0. .AND. PQIM(JLON,JLEV) > 1.0E-15 )THEN
         ZQIM = PQIM(JLON,JLEV)*PIFR(JLON,1,JLEV)/ &
           &(1. - PIFRC(JLON,1,JLEV) + PIFR(JLON,1,JLEV)* PIFRC(JLON,1,JLEV))

         PERI(JLON,JLEV)= XFII* &
           & (PRHO(JLON,1,JLEV)*ZQIM/PNI(JLON,JLEV))**(XBEXPI3)

      ENDIF
   ENDDO
ENDDO

! 4:Snow:

! 4.1 Number concentration:
PNS=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
       IF(PQSM(JLON,JLEV)>1.0E-15) PNS(JLON,JLEV)=XLBNS*&
        & (PRHO(JLON,1,JLEV)*PQSM(JLON,JLEV))**(XBEXPS)
   ENDDO
ENDDO

! 4.2 Effective radius: (Assume plates)
PERS=0.

DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
      IF(PQSM(JLON,JLEV)>1.0E-15) PERS(JLON,JLEV)= XFIS* &
           & (PRHO(JLON,1,JLEV)*PQSM(JLON,JLEV))**(XBEXPS3)
   ENDDO
ENDDO

! 5:Graupel:

! 5.1 Number concentration:
PNG=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
       IF(PQGM(JLON,JLEV)>1.0E-15) PNG(JLON,JLEV)=XLBNG*&
        & (PRHO(JLON,1,JLEV)*PQGM(JLON,JLEV))**(XBEXPG)
   ENDDO
ENDDO

! 5.2 Effective radius: (Assume plates/columns here, since XBG = 2.8 /= 3)

PERG=0.
DO JLEV=1,KLEV
   DO JLON=KIDIA,KFDIA
      IF(PQGM(JLON,JLEV)>1.0E-15) PERG(JLON,JLEV)= XFIG* &
           & (PRHO(JLON,1,JLEV)*PQGM(JLON,JLEV))**(XBEXPG3)
   ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MICRO2RAD',1,ZHOOK_HANDLE)

END SUBROUTINE MICRO2RAD
