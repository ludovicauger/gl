      REAL FUNCTION SCORR(LAT,ICHAN,JSCAN,KIDSAT)
C
      IMPLICIT NONE
C
C     ROUTINE.
C     --------
C
C     PURPOSE.
C     --------
C     ROUTINE CALLED BY GETBIAS TO GET TOVS SCAN CORRECTION
C     USING EITHER GLOBAL CORRECTIONS OR INTERPOLATED
C     LATITUDE DEPENDENT CORRECTIONS.
C
C     INTERFACE.
C     ----------
C     SCORR(LAT,ICHAN,JSCAN,KIDSAT)
C
C     INPUT.
C     ------
C     LAT    - observation latitude
C     ICHAN  - channel number
C     JSCAN  - scan position
C     KIDSAT - satellite number
C
C     OUTPUT.
C     -------
C     NONE (result returned as a function)
C
C     EXTERNALS.
C     ----------
C     NONE
C
C     AUTHOR.
C     -------
C     Brett Harris (June 97)
C
C     Declarations.
C     =============
C
      INTEGER, PARAMETER :: JPTSATS=14
      INTEGER, PARAMETER :: JPTCHAN=27
      INTEGER, PARAMETER :: JPRED=8      ! Max number of predictors+1
      INTEGER, PARAMETER :: JBAND=18     ! Max number of scan bands
C
      REAL,    INTENT(IN)  :: LAT           ! TOVS latitude
      INTEGER, INTENT(IN)  :: ICHAN         ! TOVS channel
      INTEGER, INTENT(IN)  :: JSCAN         ! scan position
      INTEGER, INTENT(IN)  :: KIDSAT        ! satellite number     
C
      REAL    :: BCCOEF(JPTCHAN,JPRED,JPTSATS)
      REAL    :: SCCOEF(JPTCHAN,18,JBAND,JPTSATS)
      INTEGER :: IBCYMD, IBCDAT, NX, NS
C
      COMMON /COMBCOR/ IBCYMD,IBCDAT,BCCOEF,SCCOEF,NX,NS
C
      INTEGER :: SBAND, BOFF
      REAL    :: BLAT, BDIV
C
      IF (NS == -1) THEN
        SCORR = SCCOEF(ICHAN,JSCAN,1,KIDSAT)
        RETURN
      ENDIF
C
      BOFF = NS/2 + 1                 ! Array offset, assume NS is even.
      BDIV = 180.0/NS + 0.0001        ! Band width.
C
      SBAND = FLOOR(LAT/BDIV) + BOFF
      BLAT = FLOOR(LAT/BDIV)*BDIV
C
      IF (LAT >= BLAT+BDIV/2) THEN
C
        IF (SBAND < JBAND) THEN
          SCORR=((LAT-(BLAT+BDIV/2))*SCCOEF(ICHAN,JSCAN,SBAND+1,KIDSAT)
     *        + ((BLAT+3*BDIV/2)-LAT)*SCCOEF(ICHAN,JSCAN,SBAND,KIDSAT))
     *          / BDIV
        ELSE
          SCORR = SCCOEF(ICHAN,JSCAN,SBAND,KIDSAT)
        ENDIF
C
      ELSEIF (LAT < BLAT+BDIV/2) THEN
C
        IF (SBAND > 1) THEN
          SCORR=((LAT-(BLAT-BDIV/2))*SCCOEF(ICHAN,JSCAN,SBAND,KIDSAT)
     *        + ((BLAT+BDIV/2)-LAT)*SCCOEF(ICHAN,JSCAN,SBAND-1,KIDSAT))
     *          / BDIV
        ELSE
          SCORR = SCCOEF(ICHAN,JSCAN,SBAND,KIDSAT)
        ENDIF

      ENDIF
C
      RETURN
      END FUNCTION SCORR
