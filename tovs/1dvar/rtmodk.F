       SUBROUTINE RTMODK(PROF,NCHAN,KCHAN,KSATID,XKN,IFAIL)   
C
C ROUTINE.
C --------
C     RTMODK 
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR TO SIMPLIFY INTERFACE TO RTTOVK 
C     JACOBIAN FORWARD MODEL (WHEN MANY PARAMETERS ARE FIXED)             
C
C INTERFACE.
C ----------
C     CALL  RTMODK(PROF,NCHAN,KCHAN,KSATID,XKN,IFAIL)
C
C INPUT.
C ------
C   PROF   - input RTTOV profile vector                           
C   NCHAN  - number of TOVS channels to be processed
C   KCHAN  - indices of TOVS channels 
C   KSATID   - satellite ID
C
C OUTPUT.
C -------
C   XKN    - array of tranposed Jacobian matrix elements
C   IFAIL  - Error code for sat id problem set to 999 if bad   
C
C EXTERNALS.
C ----------
C       RTTOVK - TOVS Jacobian forward model                     
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
      PARAMETER (JPTLNPF=67)
      PARAMETER (JPTCHAN=27)
      PARAMETER (JPTSATS=14)  !total number of TOVS satellites
C
C     Array and variable declaration
C     ==============================
      DIMENSION KSURF(1),PANGL(1),PANGS(1),KIDSAT1(3)
      COMMON /COMIDSAT/KIDSAT1
      COMMON /COMAUXRT/YEMIS,YNCLD,YPCLD,YOZONE,PANGL,PANGS,KSURF
      DIMENSION PROF(JPTLNPF),KCHAN(NCHAN),XKN(JPTLNPF,NCHAN),
     * KPFID(JPTCHAN),KCHID(JPTCHAN),PRAD(JPTCHAN)
C
C
C     1.0 Fix parameters for call to RTTOV 
C     ====================================
      IF(KSATID.EQ.0)THEN
        WRITE(0,*)' TOVSCODE: SATID PROBLEM IN RTMODK'
        IFAIL = 999
        CALL ABORT
      ENDIF  
C
      KNPF=1  
      KNCHPF=NCHAN*1  
      KLENPF=JPTLNPF
      DO ICH=1,NCHAN  
      KPFID(ICH) = 1            ! 1,1,1...
      KCHID(ICH) = KCHAN(ICH)   ! 1,2,3...
      END DO
C
      ID=0
      DO IS = 1 , 3
        IF(KSATID.EQ.KIDSAT1(IS))ID=IS
      ENDDO   
      IF(ID.EQ.0)THEN
        WRITE(0,*)' TOVSCODE: SATID PROBLEM IN RTMODK'
        IFAIL = 999
        CALL ABORT
      ENDIF  
C
      CALL RTTOVK(XKN,PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KCHID,KPFID,
     *KNCHPF,2,ID)
C
      RETURN
      END

