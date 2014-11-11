SUBROUTINE IMAGER_CLOUD_DETECT( &
&    K__Sensor,                 &
&    K__Nchans,                 &
&    K__Nclust,                 &
&    K__Cloud_Flag,             &
&    P__Cl_Fraction,            &
&    P__Cl_Mean,                &
&    P__Ov_Stddev,              &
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
USE YOMCLDDET,ONLY : S__Cloud_Detect_Setup


IMPLICIT NONE

!* Global arrays
INTEGER(KIND=JPIM),INTENT(IN)  :: K__Sensor            ! sensor id
INTEGER(KIND=JPIM),INTENT(IN)  :: K__Nchans            ! no. of channels
INTEGER(KIND=JPIM),INTENT(IN)  :: K__Nclust            ! no. of clusters
INTEGER(KIND=JPIM),INTENT(OUT) :: K__Cloud_Flag        ! output cloud flag
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__Cl_Fraction(K__Nclust) ! cluster fractions
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__Cl_Mean(K__Nchans,K__Nclust) ! cluster-mean BTs
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__Ov_Stddev(K__Nchans)   ! overall BT st.devs.
REAL(KIND=JPRB)   ,INTENT(IN)  :: P__FG_BT(K__Nchans)       ! First guess BT

!* Local variables - Setup of the imager cloud detection
INTEGER(KIND=JPIM)          :: I__Num_Imager_Chans       ! Number of used imager channels
INTEGER(KIND=JPIM), POINTER :: I__Imager_Chans(:)        ! List of used imager channels
REAL(KIND=JPRB), POINTER    :: Z__Stddev_Threshold(:)    ! Homogeneity thresholds
REAL(KIND=JPRB)             :: Z__Coverage_Threshold     ! Coverage threshold
REAL(KIND=JPRB)             :: Z__FG_Departure_Threshold ! FG departure threshold

!* Additional local variables
INTEGER(KIND=JPIM) :: I, J, IK, I_Temp_Flag
INTEGER(KIND=JPIM) :: I__Chan_Index(K__Nchans)
REAL(KIND=JPRB) :: Z__Wsqdev, Z__Sqdev(K__Nclust), Z__Intercluster
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('IMAGER_CLOUD_DETECT',0,ZHOOK_HANDLE)


!* 1.0 Initialize cloud flags as clear

K__Cloud_Flag=0


IF (S__Cloud_Detect_Setup(K__Sensor) % L__Do_Imager_Cloud_Detection) THEN


!* 1.1 Setup

  I__Num_Imager_Chans       = &
&     S__Cloud_Detect_Setup(K__Sensor) % N__Num_Imager_Chans
  I__Imager_Chans           => &
&     S__Cloud_Detect_Setup(K__Sensor) % N__Imager_Chans
  Z__Stddev_Threshold       => &
&     S__Cloud_Detect_Setup(K__Sensor) % R__Stddev_Threshold
  Z__Coverage_Threshold     = &
&     S__Cloud_Detect_Setup(K__Sensor) % R__Coverage_Threshold
  Z__FG_Departure_Threshold = &
&     S__Cloud_Detect_Setup(K__Sensor) % R__FG_Departure_Threshold


!* 1.2 Channel indexing
  I__Chan_Index(:) = 0
  DO I=1,I__Num_Imager_Chans
    I__Chan_Index(I__Imager_Chans(I))=I
  ENDDO


!* 2.0 Compute squared first guess departures for each cluster

  DO J=1,K__Nclust
    Z__Sqdev(J) = 0.0_JPRB
    DO I=1,K__Nchans
      IF (I__Chan_Index(I)==0) CYCLE
      Z__Sqdev(J) = Z__Sqdev(J) + (P__Cl_Mean(I,J)-P__FG_BT(I))**2
    ENDDO
  ENDDO


!* 2.1 Homogeneity check: Do not diagnose presence of cloud if BT
!      standard deviation falls below given threshold on at least one
!      channel.

  I_Temp_Flag=1
  DO I=1,K__Nchans
    IF (I__Chan_Index(I)==0) CYCLE
    IF (P__Ov_Stddev(I)<Z__Stddev_Threshold(I__Chan_Index(I))) I_Temp_Flag=0
  ENDDO

  IF (I_Temp_Flag==1) K__Cloud_Flag=K__Cloud_Flag+4


!* 2.2 Consistency check: Do not diagnose presence of cloud if all
!      major clusters are consistent with each other, i.e., they are
!      closer to each other than to first guess.

  Consistency_Check : DO J=2,K__Nclust
    IF (P__Cl_Fraction(J)<Z__Coverage_Threshold) CYCLE Consistency_Check
    DO IK=1,J-1
      IF (P__Cl_Fraction(IK)<Z__Coverage_Threshold) CYCLE
      Z__Intercluster = 0.0_JPRB
      DO I=1,K__Nchans
        IF (I__Chan_Index(I)==0) CYCLE
        Z__Intercluster = Z__Intercluster + (P__Cl_Mean(I,J)-P__Cl_Mean(I,IK))**2
      ENDDO
      IF (Z__Intercluster>Z__Sqdev(J) .OR. Z__Intercluster>Z__Sqdev(IK)) THEN
        K__Cloud_Flag=K__Cloud_Flag+2
        Exit Consistency_Check
      ENDIF
    ENDDO
  ENDDO Consistency_Check


!* 2.3 First guess departure check: Do not diagnose presence of cloud
!      if fraction-weighted first guess departure falls below given
!      threshold.

  Z__Wsqdev = SUM(P__Cl_Fraction(:)*Z__Sqdev(:))
  IF (Z__Wsqdev>=Z__FG_Departure_Threshold) K__Cloud_Flag=K__Cloud_Flag+1


ENDIF   ! L__Do_Imager_Cloud_Detection


IF (LHOOK) CALL DR_HOOK('IMAGER_CLOUD_DETECT',1,ZHOOK_HANDLE)

END SUBROUTINE IMAGER_CLOUD_DETECT
