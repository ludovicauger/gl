       SUBROUTINE RTMOD(PROF,NCHAN,KCHAN,KSATID,TB,IFAIL)   
C
C ROUTINE.
C --------
C     RTMOD 
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR TO SIMPLIFY INTERFACE TO RTTOV 
C     FORWARD MODEL (WHEN MANY PARAMETERS ARE FIXED)             
C
C INTERFACE.
C ----------
C     CALL  RTMOD(PROF,NCHAN,KCHAN,KSAT,TB)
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
C   TB     - array of computed brightness temperatures   
C   IFAIL  - Error code for bad sat id set to 999 if problem      
C
C EXTERNALS.
C ----------
C       RTTOV - TOVS forward model                     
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
      DIMENSION PROF(JPTLNPF),KCHAN(NCHAN),TB(NCHAN),
     * KPFID(JPTCHAN),KCHID(JPTCHAN),PRAD(JPTCHAN)
C
C
C     1.0 Fix parameters for call to RTTOV 
C     ====================================
      IF(KSATID.EQ.0)THEN
       WRITE(0,*)' TOVSCODE: ID PROBLEM IN RTMOD:'
       IFAIL = 999
       CALL ABORT
      ENDIF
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
        IF (KSATID.EQ.KIDSAT1(IS).AND.KSATID.NE.0)ID=IS
      ENDDO    
      IF(ID.EQ.0)THEN
       WRITE(0,*)' TOVSCODE: ID PROBLEM IN RTMOD:'
       IFAIL = 999
       CALL ABORT
      ENDIF
C      
      CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KCHID,KPFID,
     *KNCHPF,PRAD,TB,ID)
C
      RETURN
      END

