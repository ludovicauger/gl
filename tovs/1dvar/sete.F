       SUBROUTINE SETE(KSATID,PROFB,KSFTYP,IRETYP,NDVCH,KDVCH,
     *  TBSDEV,ETB)
C
C ROUTINE.
C --------
C     SETE       
C
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY VARAN SETUP TB ERROR COVARIANCE MATRIX
C
C
C INTERFACE.
C ----------
C     CALL SETE(KSATID,IRETYP,NDVCH,KDVCH,TBSDEV,ETB)
C
C
C INPUT.
C ------
C   KSATID - TOVS satellite ID
C   PROFB  - Model profile
C   KSFTYP - Surface type 
C   IRETYP - TOVS cloud clearing path
C   NDVCH  - number of adjusting TOVS channels
C   KDVCH  - indices of adjusting TOVS channels
C
C
C OUTPUT.
C -------
C   TBSDEV - brightness temperature error standard deviations  
C   ETB    - brightness temperature error covariance matrix    
C
C
C EXTERNALS.
C ----------
C       NONE
C
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
      PARAMETER (JPTSATS=14)
      PARAMETER (JPTTYPS= 3)
      PARAMETER (JPTCHAN=27)
      PARAMETER (JPFCHAN=27)
      PARAMETER (JPRTLEV=40)
      PARAMETER (JPTLNPF=67)
      PARAMETER (IUTMP=77)
C
C     Array and variable declaration
C     ==============================
      DIMENSION
     * RMTBERR(JPTSATS,JPTTYPS,JPTCHAN),ETB(NDVCH,NDVCH),
     * KDVCH(NDVCH),TBSDEV(NDVCH),PROFB(JPTLNPF)
C
C     Common statements
C     -----------------
      COMMON /COMTBER/RMTBERR
C
C
C     1.0  Build up matrix from diagonals
C     ===================================
      IF(IRETYP.EQ.32) IREC=1
      IF(IRETYP.EQ.16) IREC=2
      IF(IRETYP.EQ. 8) IREC=3
C              
      DO J=1,NDVCH
C..Sea-ice check
      IF (KSFTYP.EQ.1.AND.PROFB(58).LE.271.45 .AND.
     * (KDVCH(J).EQ.6 .OR. KDVCH(J).EQ.7 .OR. KDVCH(J).EQ.8 .OR.
     * KDVCH(J).EQ.9 .OR. KDVCH(J).EQ.10 .OR. KDVCH(J).EQ.13 
     * .OR. KDVCH(J).EQ.22)) THEN
        TBSDEV(J) = 2.0                         ! set to 2K
      ELSE
        TBSDEV(J)=RMTBERR(KSATID,IREC,KDVCH(J))
      ENDIF
      ENDDO
C
      DO I=1,NDVCH
      DO J=1,NDVCH
      IF (I.EQ.J) THEN
      ETB(I,J)=TBSDEV(J)*TBSDEV(J)
      ELSE
      ETB(I,J)=0.0
      ENDIF
      END DO
      END DO
C
C     4.0  End of routine
C     ===================
      RETURN
      END
