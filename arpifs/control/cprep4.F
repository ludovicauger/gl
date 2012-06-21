      SUBROUTINE CPREP4(CDCONF,LDBACK,LDOVER)


      USE YOMLUN   , ONLY : NULOUT   ,NULFPOS
      USE YOMCT0   , ONLY : CFPNCF   ,LFPART2  ,LFDBOP
      USE YOMFPC   , ONLY : NFPSPLIT ,MFP3DYN  ,MFP2DYN  ,NFPTRSPLIT,
     &            LFPSPLIT
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMFP4L  , ONLY : NDYNFPL
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : LINC     ,NFDBREF
      USE YOMDYN   , ONLY : TSTEP

#ifdef DOC

!**** *CPREP4*  - TRANSFORMATION FILE ARPEGE TO FILE ARPEGE

!     PURPOSE.
!     --------
!        To transform a file ARPEGE into an other file ARPEGE, using
!        FULL-POS package

!**   INTERFACE.
!     ----------
!       *CALL* *CPREP4*

!        EXPLICIT ARGUMENTS
!        --------------------
!           CDCONF : configuration of STEPO
!           LDBACK : .TRUE. to come back to the input geometry after pp.
!           LDOVER : .TRUE. if post-processing is finished for the current step 

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CLVFP,CLHFP,CLLFP,CLWFP, CL
      CHARACTER*9 CDCONF

!     CLVFP : Configuration for vertical post-processing
!     CLHFP : Configuration for horizontal post-processing
!     CLLFP : Configuration for lagged post-processing
!     CLWFP : Configuration for IOPACK
!     ------------------------------------------------------------------

!*       1.    HORIZONTAL INTERPOLATIONS
!              -------------------------

!       1.0  CONTROL IF POST-PROCESSING IS OVER

      OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
      REWIND(NULFPOS)
      ISTEP=NSTEP
      IF (LINC) THEN
        IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
      ELSE
        IINC=ISTEP
      ENDIF
      INFILE=-9999999
      READ(NULFPOS,'(I4.4)',ERR=101,END=101,IOSTAT=IOS) INFILE
 101  CONTINUE
      IF (IOS.GT.0) THEN
        CALL ABOR1 ('INTERNAL ERROR ON FILE')
      ELSEIF(IOS.LT.0) THEN
        INFILE=-9999999
      ENDIF
      LDOVER=INFILE.EQ.IINC
      CLOSE(UNIT=NULFPOS,STATUS='KEEP')

      IF (.NOT.LFPART2) THEN
        IF (.NOT.LDOVER) THEN

!           1.1  FINISH PREVIOUS STEP AND MAKE RESTART FILE IF NECESSARY

          WRITE(NULOUT,*) ' FIRST PART OF CPREP4 '
          IF (LDBACK) THEN
            IF (CDCONF(1:1).EQ.'0') THEN
              CDCONF(1:1)='R'
            ELSEIF (CDCONF(1:1).EQ.'A') THEN
              CDCONF(1:1)='F'
            ELSE
              CDCONF(2:9)='00000000'
              CALL STEPO(CDCONF)
              CDCONF(1:1)='R'
            ENDIF
          ELSE
            IF (CDCONF(1:1).NE.'0'.AND.CDCONF(1:1).NE.'A') THEN
              CDCONF(2:9)='00000000'
              CALL STEPO(CDCONF)
            ENDIF
          ENDIF

!              1.2  HORIZONTAL POST-PROCESSING

          NDYNFPL=0
          CALL GRIDFPOS(.TRUE.,.TRUE.,.TRUE.,.TRUE.,
     &     NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
          IF( .NOT.LFPART2.AND.LFPSPLIT ) THEN
            IMAXLOOP=MFP3DYN/NFPSPLIT + 1
            DO J=1,IMAXLOOP
              IF( J.EQ.IMAXLOOP ) THEN
                NFPSPLIT=MOD(MFP3DYN,NFPSPLIT)+MFP2DYN
              ENDIF
              print *,'LOOP... J NFPSPLIT IMAXLOOP NFPTRSPLIT',
     &         J,NFPSPLIT,IMAXLOOP,NFPTRSPLIT
              CDCONF(1:1)='0'
              CALL DYNFPOS(CDCONF,.FALSE.)
              CDCONF(2:9)='00000000'
              CALL STEPO(CDCONF)
              NFPTRSPLIT=NFPTRSPLIT+NFPSPLIT
            ENDDO
          ELSE
            CALL DYNFPOS(CDCONF,.FALSE.)
            CDCONF(2:9)='00000000'
            CALL STEPO(CDCONF)
          ENDIF

!              1.3  GO TO OUTPUT GEOMETRY

          CALL NMICLOSE
#ifndef SX4 
          CALL ENDIOS
#endif
          IF(LFDBOP) THEN
            ISTAT=ICLOSEFDB(NFDBREF)
          ENDIF
          CALL MATCLOSE(2)
          LFPART2=.TRUE.
          CALL FREEMEM
          CALL CNT0
          LFPART2=.FALSE.
        ELSE
          CDCONF(1:1)='0'
          RETURN
        ENDIF
      ELSE

!*       2.    VERTICAL INTERPOLATIONS
!              -----------------------

        WRITE(NULOUT,*) ' SECOND PART OF CPREP4 '

!           2.2  VERTICAL POST-PROCESSING

        NDYNFPL=0
        CALL GRIDFPOS(.TRUE.,.TRUE.,.TRUE.,.TRUE.,
     &   NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
        CDCONF(1:1)='0'
        CALL DYNFPOS(CDCONF,.TRUE.)
        CDCONF(2:9)='00000000'
        CALL STEPO(CDCONF)
        CDCONF(1:1)='0'

!           2.3  SIGNAL POST-PROCESSING IS OVER

        OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
        REWIND(NULFPOS)
        ISTEP=NSTEP
        IF (LINC) THEN
          IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
        ELSE
          IINC=ISTEP
        ENDIF
        WRITE(NULFPOS,'(I4.4)') IINC
        CLOSE(UNIT=NULFPOS,STATUS='KEEP')

!           2.4  GO BACK TO INPUT GEOMETRY

        IF (LDBACK) THEN
          CALL NMICLOSE
          CALL ENDIOS
          IF(LFDBOP) THEN
            ISTAT=ICLOSEFDB(NFDBREF)
          ENDIF
          CALL MATCLOSE(2)
          LFPART2=.FALSE.
          CALL FREEMEM
          CALL CNT0
        ELSE
          RETURN
        ENDIF

      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE CPREP4
