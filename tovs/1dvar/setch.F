      SUBROUTINE SETCH(KSATID,IRETYP,NCH,KCH)
C
C ROUTINE.
C --------
C     SETCH   
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR TO SET NUMBER OF CHANNELS AND THEIR
C     INDICES TO BE USED IN THE 1DVAR ADJUSTMENT (OR USED TO SPECIFY
C     CHANNELS REQUIRED IN RT MODEL)
C
C INTERFACE.
C ----------
C     CALL SETCH(KSATID,IRETYP,NCH,KCH) 
C
C INPUT.
C ------
C   KSATID - satellite ID                                      
C   IRETYP - cloud clearing path                               
C
C OUTPUT.
C -------
C   NCH  - number channels to be used                        
C   KCH  - array  channel indices                            
C
C EXTERNALS.
C ----------
C       NONE
C AUTHOR.
C -------
C Tony McNally (July 95)
C
      PARAMETER (JPTSATS=14)
      PARAMETER (JPTTYPS= 3)
      PARAMETER (JPTCHAN=27)
C
C     Array and variable declaration
C     ==============================
C
C     0.0  Array and variable declaration
C     ===================================
      COMMON /COM1DCH/N1DCHAN,K1DCHAN
      COMMON /COMFMCH/NFMCHAN,KFMCHAN
C
      DIMENSION N1DCHAN(JPTSATS,JPTTYPS),KCH(JPTCHAN),
     * K1DCHAN(JPTSATS,JPTTYPS,JPTCHAN),NFMCHAN(JPTSATS),
     * KFMCHAN(JPTSATS,JPTCHAN)
C
C
C     1.0  Select channels on basis of retrieval type
C     ===============================================
      IF (KSATID.LT.5.OR.KSATID.GT.14) STOP 'ID ERROR:'
C
      IF (IRETYP.EQ.32) THEN
      NCH=N1DCHAN(KSATID,1)
      DO ICH=1,NCH
      KCH(ICH)= K1DCHAN(KSATID,1,ICH)
      END DO 
      ELSE IF (IRETYP.EQ.16) THEN
      NCH=N1DCHAN(KSATID,2)
      DO ICH=1,NCH
      KCH(ICH)= K1DCHAN(KSATID,2,ICH)
      END DO
      ELSE IF (IRETYP.EQ. 8) THEN
      NCH=N1DCHAN(KSATID,3)
      DO ICH=1,NCH
      KCH(ICH)= K1DCHAN(KSATID,3,ICH)
      END DO
      ELSE IF (IRETYP.EQ. 4) THEN !all channels
      NCH=NFMCHAN(KSATID)
      DO ICH=1,NCH
      KCH(ICH)= KFMCHAN(KSATID,ICH)
      END DO
      ELSE
      STOP 'TYPE ERROR: IN SETCH'
      ENDIF
C
C     2.0  End of routine
C     ===================
      RETURN
      END
