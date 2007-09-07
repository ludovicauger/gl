SUBROUTINE AER_SCAVIN &
 & ( KIDIA , KFDIA  , KLON , KLEV , KAER , KSTART, KSTEP, &
 &   PDP   , PDZ    , PRHO , PFLXR, PFLXS, PQLIQ , PAERO, PTAERI, PTSTEP, &
 &   PTAERO, PFAERO &
 & )

!*** * AER_SCAVIN* - IN-CLOUD SCAVENGING OF TRACERS


! N.B.: only SEA-SALT and DUST are presently catered for.
! =======================================================


!**   INTERFACE.
!     ----------
!          *AER_SCAVIN* IS CALLED FROM *CALLPAR*.

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*
!        FROM O. BOUCHER (LOA, 1998-03) in_scav

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2004-05-07

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST    ,ONLY : RG, RNAVO

USE YOEAERATM ,ONLY : RMASSE

USE YOEAERSNK ,ONLY : RFRDD, RFRSS, RFRAER 
USE YOEAERSRC ,ONLY : NINDAER

USE YOMLUN   , ONLY : NULOUT
USE YOEDBUG   ,ONLY : KSTPDBG

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV, KAER, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KSTART ! Argument not used

REAL(KIND=JPRB),INTENT(IN)    :: PDP(KLON,KLEV)    , PDZ(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PQLIQ(KLON,KLEV)  , PRHO(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PFLXR(KLON,KLEV+1), PFLXS(KLON,KLEV+1)
REAL(KIND=JPRB),INTENT(IN)    :: PAERO(KLON,KLEV)  , PTAERI(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP

REAL(KIND=JPRB),INTENT(OUT)   :: PFAERO(KLON), PTAERO(KLON,KLEV)

!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JK, JL, IBIN, ITYP

REAL(KIND=JPRB) :: ZSCAV(KLON,KLEV), ZAEROP1(KLON,KLEV)
REAL(KIND=JPRB) :: ZBETA, ZBETAK, ZBETAR, ZCST1, ZDP, ZDX, ZDZ, ZFRAC, ZFUNC, ZMASSE, ZRHO
REAL(KIND=JPRB) :: ZEPSQLIQ
LOGICAL :: LLPRINT

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SCAVIN',0,ZHOOK_HANDLE)

!- PAERO  in kg cm-3
!  PDZ    in m
!  PFLXx  in kg m-2 s-1
!  PQLIQ  in kg kg-1
!  PRHO   in kg m-3
!  ZSCAV  a fraction N.D.
!  PTAERI in kg m-3 s-1
!  PTAERO in KG m-3 s-1

LLPRINT=.FALSE.
DO JL=1,3
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO

ZEPSQLIQ=1.E-18_JPRB
ZMASSE=RMASSE(KAER)
ZCST1=ZMASSE*RNAVO/PTSTEP
ZFRAC=RFRAER

DO JL=KIDIA,KFDIA
  PFAERO(JL)=0._JPRB
ENDDO

ITYP=NINDAER(KAER)/10
IBIN=NINDAER(KAER)-ITYP*10

IF (LLPRINT) THEN
  WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV0'',I3,3I8,F6.0)') KSTEP,NINDAER(KAER),ITYP,IBIN,PTSTEP
ENDIF

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

!-- initialisation
    ZFRAC=RFRAER

    IF (ITYP == 1) THEN
      ZSCAV(JL,JK)=RFRSS(IBIN)
    ELSEIF (ITYP == 2) THEN
      ZSCAV(JL,JK)=RFRDD(IBIN)
    ELSEIF (ITYP == 3) THEN
      ZSCAV(JL,JK)=0._JPRB
    ELSEIF (ITYP == 4) THEN
      ZSCAV(JL,JK)=0._JPRB
    ELSEIF (ITYP == 5) THEN
      ZSCAV(JL,JK)=0._JPRB
    ELSEIF (ITYP == 6) THEN
      ZSCAV(JL,JK)=0._JPRB
    ENDIF

    ZRHO=PRHO(JL,JK)                          ! in kg m-3
    ZDZ =PDZ(JL,JK)                           ! in m
    ZDP =PDP(JL,JK)                           ! in Pa (kg m-1 s-2) 

    ZAEROP1(JL,JK)=PAERO(JL,JK)+PTAERI(JL,JK)*PTSTEP

!-- scavenging
    ZBETAK=PFLXR(JL,JK+1)-PFLXR(JL,JK) + PFLXS(JL,JK+1)-PFLXS(JL,JK)   ! in kg m-2 s-1
    ZBETA=ZBETAK

!-- security added
    IF (PQLIQ(JL,JK) > ZEPSQLIQ ) THEN
!      ZBETA=ZBETA / (ZDZ*ZRHO*PQLIQ(JL,JK))                   ! in s-1
      ZBETA=ZBETA / (ZDP*PQLIQ(JL,JK)/RG)                     ! in s-1
    ENDIF

    IF (LLPRINT .AND. ZBETA /= 0._JPRB .AND. PQLIQ(JL,JK) > ZEPSQLIQ ) THEN
      WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV1'',5I3,(7E10.3))') KSTEP,JL,JK,ITYP,IBIN,ZBETAK,ZBETA,ZSCAV(JL,JK),ZDZ,ZRHO,PQLIQ(JL,JK)
    ENDIF

    ZBETA=MIN( 200._JPRB, MAX( ZBETA, 0._JPRB ))
    ZFUNC=EXP(-ZSCAV(JL,JK)*ZBETA*PTSTEP)                     ! N.D.       (N.D.)

!-- original
!    ZDX = PAERO(JL,JK)*(ZFUNC - 1._JPRB)	              ! in kg cm-3
!    PTAERO(JL,JK) = PTAERI(JL,JK)+ZDX/PTSTEP		      ! in kg cm-3 s-1
!    PFAERO(JL) = PFAERO(JL) - ZDX &
!      & / RNAVO * ZMASSE*1.E03_JPRB*ZDZ/PTSTEP               ! in kg m-2 s-1

!    ZDX = PAERO(JL,JK)*(ZFUNC - 1._JPRB)	              ! in kg kg-1
    ZDX = ZAEROP1(JL,JK)*(ZFUNC - 1._JPRB)                    ! in kg kg-1
    PTAERO(JL,JK) = PTAERI(JL,JK) + ZDX/PTSTEP                ! in kg kg-1 s-1
    	
!-- factor ZMASSE/RNAVO =1.

    PFAERO(JL) = PFAERO(JL) - ZDX/PTSTEP * ZDP/RG             ! in kg m-2 s-1
    
    IF (LLPRINT .AND. ZBETA > 0._JPRB) THEN
      WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV2'',5I3,(9E10.3))') KSTEP,JL,JK,ITYP, &
       & IBIN,PAERO(JL,JK),PTAERI(JL,JK),PTAERO(JL,JK),ZBETA,ZFUNC,ZDX, &
       & PFAERO(JL)
    ENDIF

!-- reevaporation
!-- security on fluxes added
    IF (ZBETAK < 0._JPRB .AND. PFLXR(JL,JK)+PFLXS(JL,JK) > 0._JPRB) THEN
      ZBETAR=ZBETAK/(PFLXR(JL,JK)+PFLXS(JL,JK))
    ELSE
      ZBETAR=ZBETAK
    ENDIF

    IF ( PFLXR(JL,JK+1)+PFLXS(JL,JK+1) == 0._JPRB) THEN
!-- total reevaporation
      ZBETAR=MIN(MAX(0._JPRB, -ZBETAR), 1._JPRB)              ! N.D.
    ELSE
!-- non total reevaporation for the aerosols
      ZBETAR=MIN(MAX(0._JPRB, -ZBETAR)*ZFRAC, 1._JPRB)        ! N.D.
    ENDIF
!-- original
!    ZDX = ZBETAR*PFAERO(JL)*RNAVO / (ZMASSE*1.E03_JPRB*ZDZ/PTSTEP)

!-- factor ZMASSE/RNAVO =1.

!-- original
!    ZDX = ZBETAR*PFAERO(JL) / (ZDZ/PTSTEP)

    ZDX = ZBETAR*PFAERO(JL) * RG/ZDP *PTSTEP
    PTAERO(JL,JK) = PTAERO(JL,JK) + ZDX/PTSTEP
    PFAERO(JL) = (1._JPRB-ZBETAR) * PFAERO(JL)
    IF (LLPRINT .AND. ZBETAR > 0._JPRB) THEN
      WRITE(UNIT=NULOUT,FMT='(1x,''ZSCAV3'',5I3,(11E10.3))') KSTEP,JL,JK,ITYP,IBIN,&
       & PAERO(JL,JK),ZAEROP1(JL,JK),PTAERI(JL,JK),PTAERO(JL,JK),PFAERO(JL),ZBETAR,ZDX
    ENDIF
  ENDDO
ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SCAVIN',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SCAVIN
