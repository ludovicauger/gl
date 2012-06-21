       SUBROUTINE CHKTB1B(NCH,KCH,TBM,TBB,PROFB,KSFTYP,IFAIL)       
C
C ROUTINE.
C --------
C     CHKTB1B  
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR1B TO CHECK BACKGROUND AND MEASURED TB
C
C INTERFACE.
C ----------
C     CALL CHKTB1B(NCH,KCH,TBM,TBB,PROFB,KSFTYP,IFAIL)          
C
C INPUT.
C ------
C   NCH    - number of channels 
C   KCH    - indices of channels
C   TBM    - measured brightness temperatures
C   TBB    - background brightness temperatures
C   PROFB  - model background profile (to detect sea ice)
C   KSFTYP - TOVS surface type
C
C OUTPUT.
C -------
C   IFAIL   - error code (0=OK)
C
C EXTERNALS.
C ----------
C       NONE
C AUTHOR.
C -------
C Tony McNally (July 95)
C
C
      PARAMETER (JPTCHAN=27)  !total number of TOVS channels
      PARAMETER (JPSFTYP= 3)  !number of TOVS surface types
      PARAMETER (JPTLNPF=67)  !number elements in profile vec
C
C     Array and variable declaration
C     ==============================
      DIMENSION KCH(NCH),TBM(NCH),TBB(NCH),DTB(JPTCHAN),PROFB(JPTLNPF)
C
C
C     1.0 Apply gross check to TBs
C     ============================
      IFAIL=0
      DO JCH=1,NCH
      IF(TBM(JCH).LT.150.OR.TBM(JCH).GT.350.) THEN
c     PRINT*,'MEASUREMENT PROBLEM:',KCH(JCH),'=',TBM(JCH)
      IFAIL=1000*KCH(JCH)                                       
      ENDIF
      END DO
C
      DO JCH=1,NCH
      IF(TBB(JCH).LT.150.OR.TBB(JCH).GT.350.) THEN
      PRINT*,'MODEL TB PROBLEM:',KCH(JCH),'=',TBM(JCH)
      IFAIL=1000*KCH(JCH)                                       
      ENDIF
      END DO
C
C     2.0 Apply gross check to TB departures
C     ======================================
      DO JCH=1,NCH
      DTB(JCH)=TBM(JCH)-TBB(JCH)
      IF (DTB(JCH).LT.-20..OR.DTB(JCH).GT.20.) THEN
c     PRINT*,'DELTA TB PROBLEM (continuing):',KCH(JCH),'=',DTB(JCH)
c     IFAIL=1000*KCH(JCH)                                       
      ENDIF
      END DO
C
C     2.0 Apply specific cloud check to window channels
C     =================================================
      IWDWSEL=8 
      DTBWDW=0.0
      IF (KSFTYP.EQ.1.AND.PROFB(58).GT.271.45) THEN
      COLDLIM=-4.0
      ELSE IF (KSFTYP.EQ.1.AND.PROFB(58).LE.271.45) THEN
      COLDLIM=-10.0
      ELSE IF (KSFTYP.EQ.0) THEN
      COLDLIM=-10.0
      ENDIF
C
      DO JCH=1,NCH
      IF(KCH(JCH).EQ.IWDWSEL) DTBWDW=DTB(JCH)
      END DO
      IF(DTBWDW.LT.COLDLIM) THEN
c     PRINT*,'WINDOW CH PROBLEM (continuing):',IWDWSEL,'=',DTBWDW,KSFTYP
c     IFAIL=100
c     PRINT*,'WINDOW CH PROBLEM:',IWDWSEL,'=',DTBWDW,KSFTYP
      ENDIF
C
C     2.0 End of routine
C     ==================
      RETURN
      END








