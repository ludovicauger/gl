SUBROUTINE IMAGER_CLOUD_DETECT( &
&    K__SENSOR,                 &
&    K__NCHANS,                 &
&    K__NCLUST,                 &
&    K__CLOUD_FLAG,             &
&    P__CL_FRACTION,            &
&    P__CL_MEAN,                &
&    P__OV_STDDEV,              &
&    P__FG_BT )

!*** *IMAGER_CLOUD_DETECT* - Initial cloud flagging for advanced sounders
!                            using collocated imager information

!    AUTHOR: Reima Eresmaa      DATE: 12-Feb-2013

!    PURPOSE.
!    -------
!    Provide additional information for the cloud detection of advanced
!    infrared sounder radiances. A preliminary indicator of presence of
!    clouds in the sounder field-of-view (FOV) is derived using statistical
!    radiance information within collocated clusters of imager pixels.

!**  INTERFACE.
!    ---------
!**  *CALL* * IMAGER_CLOUD_DETECT( )* (FROM HRETR)
!    WHERE K__Sensor      : Satellite sensor id
!          K__Nchans      : Number of forward-modelled imager channels
!          K__Nclust      : Highest possible number of clusters
!          K__Cloud_Flag  : Output cloud flag (0-7, 0=clear)
!          P__Cl_Fraction : Fractional coverage of each cluster within FOV
!          P__Cl_Mean     : Cluster-mean brightness temperature (BT) on each channel
!          P__Ov_Stddev   : Overall BT standard deviation on each channel
!          P__FG_BT       : Forward-modelled BT on each channel

!**  EXTERNALS.
!    ---------
!    None.

!**  MODIFICATIONS.
!    -------------
!    None.

USE PARKIND1 ,ONLY : JPIM, JPRB
USE YOMHOOK  ,ONLY : LHOOK, DR_HOOK
USE YOMCLDDET,ONLY : S__CLOUD_DETECT_SETUP


IMPLICIT NONE

!* Global arrays
INTEGER(KIND=JPIM),INTENT(IN)  :: K__SENSOR            ! sensor id
INTEGER(KIND=JPIM),INTENT(IN)  :: K__NCHANS            ! no. of channels
INTEGER(KIND=JPIM),INTENT(IN)  :: K__NCLUST            ! no. of clusters
INTEGER(KIND=JPIM),INTENT(OUT) :: K__CLOUD_FLAG        ! output cloud flag
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__CL_FRACTION(K__NCLUST) ! cluster fractions
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__CL_MEAN(K__NCHANS,K__NCLUST) ! cluster-mean BTs
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__OV_STDDEV(K__NCHANS)   ! overall BT st.devs.
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__FG_BT(K__NCHANS)       ! First guess BT

!* Local variables - Setup of the imager cloud detection
INTEGER(KIND=JPIM)          :: I__NUM_IMAGER_CHANS       ! Number of used imager channels
INTEGER(KIND=JPIM), POINTER :: I__IMAGER_CHANS(:)        ! List of used imager channels
REAL(KIND=JPRB), POINTER    :: Z__STDDEV_THRESHOLD(:)    ! Homogeneity thresholds
REAL(KIND=JPRB)             :: Z__COVERAGE_THRESHOLD     ! Coverage threshold
REAL(KIND=JPRB)             :: Z__FG_DEPARTURE_THRESHOLD ! FG departure threshold

!* Additional local variables
INTEGER(KIND=JPIM) :: I, J, IK, I_TEMP_FLAG
INTEGER(KIND=JPIM) :: I__CHAN_INDEX(K__NCHANS)
REAL(KIND=JPRB) :: Z__WSQDEV, Z__SQDEV(K__NCLUST), Z__INTERCLUSTER
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('IMAGER_CLOUD_DETECT',0,ZHOOK_HANDLE)


!* 1.0 Initialize cloud flags as clear

K__CLOUD_FLAG=0


IF (S__CLOUD_DETECT_SETUP(K__SENSOR) % L__DO_IMAGER_CLOUD_DETECTION) THEN


!* 1.1 Setup

  I__NUM_IMAGER_CHANS       = &
&     S__CLOUD_DETECT_SETUP(K__SENSOR) % N__NUM_IMAGER_CHANS
  I__IMAGER_CHANS           => &
&     S__CLOUD_DETECT_SETUP(K__SENSOR) % N__IMAGER_CHANS
  Z__STDDEV_THRESHOLD       => &
&     S__CLOUD_DETECT_SETUP(K__SENSOR) % R__STDDEV_THRESHOLD
  Z__COVERAGE_THRESHOLD     = &
&     S__CLOUD_DETECT_SETUP(K__SENSOR) % R__COVERAGE_THRESHOLD
  Z__FG_DEPARTURE_THRESHOLD = &
&     S__CLOUD_DETECT_SETUP(K__SENSOR) % R__FG_DEPARTURE_THRESHOLD


!* 1.2 Channel indexing
  I__CHAN_INDEX(:) = 0
  DO I=1,I__NUM_IMAGER_CHANS
    I__CHAN_INDEX(I__IMAGER_CHANS(I))=I
  ENDDO


!* 2.0 Compute squared first guess departures for each cluster

  DO J=1,K__NCLUST
    Z__SQDEV(J) = 0.0_JPRB
    DO I=1,K__NCHANS
      IF (I__CHAN_INDEX(I)==0) CYCLE
      Z__SQDEV(J) = Z__SQDEV(J) + (P__CL_MEAN(I,J)-P__FG_BT(I))**2
    ENDDO
  ENDDO


!* 2.1 Homogeneity check: Do not diagnose presence of cloud if BT
!      standard deviation falls below given threshold on at least one
!      channel.

  I_TEMP_FLAG=1
  DO I=1,K__NCHANS
    IF (I__CHAN_INDEX(I)==0) CYCLE
    IF (P__OV_STDDEV(I)<Z__STDDEV_THRESHOLD(I__CHAN_INDEX(I))) I_TEMP_FLAG=0
  ENDDO

  IF (I_TEMP_FLAG==1) K__CLOUD_FLAG=K__CLOUD_FLAG+4


!* 2.2 Consistency check: Do not diagnose presence of cloud if all
!      major clusters are consistent with each other, i.e., they are
!      closer to each other than to first guess.

  CONSISTENCY_CHECK : DO J=2,K__NCLUST
    IF (P__CL_FRACTION(J)<Z__COVERAGE_THRESHOLD) CYCLE CONSISTENCY_CHECK
    DO IK=1,J-1
      IF (P__CL_FRACTION(IK)<Z__COVERAGE_THRESHOLD) CYCLE
      Z__INTERCLUSTER = 0.0_JPRB
      DO I=1,K__NCHANS
        IF (I__CHAN_INDEX(I)==0) CYCLE
        Z__INTERCLUSTER = Z__INTERCLUSTER + (P__CL_MEAN(I,J)-P__CL_MEAN(I,IK))**2
      ENDDO
      IF (Z__INTERCLUSTER>Z__SQDEV(J) .OR. Z__INTERCLUSTER>Z__SQDEV(IK)) THEN
        K__CLOUD_FLAG=K__CLOUD_FLAG+2
        EXIT CONSISTENCY_CHECK
      ENDIF
    ENDDO
  ENDDO CONSISTENCY_CHECK


!* 2.3 First guess departure check: Do not diagnose presence of cloud
!      if fraction-weighted first guess departure falls below given
!      threshold.

  Z__WSQDEV = SUM(P__CL_FRACTION(:)*Z__SQDEV(:))
  IF (Z__WSQDEV>=Z__FG_DEPARTURE_THRESHOLD) K__CLOUD_FLAG=K__CLOUD_FLAG+1


ENDIF   ! L__Do_Imager_Cloud_Detection


IF (LHOOK) CALL DR_HOOK('IMAGER_CLOUD_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE IMAGER_CLOUD_DETECT
