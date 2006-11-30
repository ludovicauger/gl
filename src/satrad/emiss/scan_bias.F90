
!***********************************************************************
      SUBROUTINE SCAN_BIAS (ISAT, FLY, ZENITH, DTB)
      
!* NOAA-15/16 AMSU-A scan bias correction from F. Weng (NOAA/NESDIS) for channels 1-3, 15
!* P. Bauer 05/01
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB

      USE YOAMSU  , ONLY : NFREQ, MFREQ, NCOFF, A, ICHID
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE
      
!* common variables
      REAL(KIND=JPRB)   , INTENT (OUT), DIMENSION (MFREQ) :: DTB    ! bias correction for all channels (0.0 for chan. 4-14)
      REAL(KIND=JPRB)   , INTENT (IN)                     :: ZENITH ! local zenith angle in rad.
      REAL(KIND=JPRB)   , INTENT (IN)                     :: FLY    !  asc./desc. (1 or 2)
      INTEGER(KIND=JPIM), INTENT (IN)                     :: ISAT   ! satellite id (15 or 16), asc./desc. (1 or 2)
      
!* local variables
      INTEGER(KIND=JPIM) :: IOFF, JOFF, ICHAN ,IFLY
      
      IFLY = NINT(FLY)

      IF (IFLY == 0) THEN
        IOFF = 0
      ELSE IF (ISAT == 15 .AND. IFLY == 1) THEN
        IOFF = 1 * NCOFF 
      ELSE IF (ISAT == 15 .AND. IFLY == 2) THEN
        IOFF = 2 * NCOFF 
      ELSE IF (ISAT == 16 .AND. IFLY == 1) THEN
        IOFF = 3 * NCOFF 
      ELSE IF (ISAT == 16 .AND. IFLY == 2) THEN
        IOFF = 4 * NCOFF 
      ELSE
        WRITE (NULOUT,*) 'SCAN_BIAS: BAD VALUES FOR ISAT,IFLY: ',ISAT,IFLY
        CALL ABOR1 ('SCAN_BIAS: BAD VALUES FOR ISAT AND IFLY')
      ENDIF

      DTB(:) = 0.0
      DO ICHAN = 1, NFREQ
         JOFF = (ICHAN - 1) * NCOFF * 5
         DTB (ICHID (ICHAN)) = A (1+IOFF+JOFF) * EXP (-0.5 * ((ZENITH - A (2+IOFF+JOFF)) / A (3+IOFF+JOFF)) ** 2.0) &
	 &                   + A (4+IOFF+JOFF) + (A (5+IOFF+JOFF) + A (6+IOFF+JOFF) * ZENITH) * ZENITH
         DTB (ICHID (ICHAN)) = -DTB (ICHID (ICHAN))
      ENDDO  	 
                  
      RETURN
      END SUBROUTINE SCAN_BIAS
!***********************************************************************
      
