SUBROUTINE CPREP4(CDCONF,LDBACK,LDOVER)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULFPOS  ,NPPPSH
USE YOMCT0   , ONLY : CFPNCF   ,LFPART2  ,LFDBOP   ,LELAM    ,LARPEGEF,&
                     &LCRAYPVP
USE YOMFPC   , ONLY : NFPSPLIT ,MFP3DYN  ,MFP2DYN  ,NFPTRSPLIT,&
            &LFPSPLIT ,CFPFMT   ,NFPINCR
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
USE YOMFP4L  , ONLY : NDYNFPL
USE YOMCT3   , ONLY : NSTEP
USE YOMOP    , ONLY : LINC     ,NFDBREF  ,CFNPL
USE YOMDYN   , ONLY : TSTEP
USE YOMFPCT0 , ONLY : NFPCT0   ,FPINCR
USE YOMSP    , ONLY : SPA3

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
!        99-01-26 R. El Khatib LAM domain to global model ("bogussing") + NFPCT0
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ICLOSEFDB



!     DUMMY LOGICAL SCALARS
LOGICAL LDBACK
LOGICAL LDOVER



CHARACTER*1 CLVFP,CLHFP,CLLFP,CLWFP, CL
CHARACTER*9 CDCONF
CHARACTER*16 CLLEC

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFILE, IINC, IMAXLOOP, INFILE, IOS, ISTAT, ISTEP, J, IREP, INBARI

!     LOCAL LOGICAL SCALARS
LOGICAL LLEXIST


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
  IINC=NINT(REAL(ISTEP,JPRB)*TSTEP/3600._JPRB)
ELSE
  IINC=ISTEP
ENDIF
INFILE=-9999999
READ(NULFPOS,'(I4.4)',ERR=101,END=101,IOSTAT=IOS) INFILE
101 CONTINUE
IF (IOS > 0) THEN
  CALL ABOR1 ('INTERNAL ERROR ON FILE')
ELSEIF(IOS < 0) THEN
  INFILE=-9999999
ENDIF
LDOVER=INFILE == IINC
CLOSE(UNIT=NULFPOS,STATUS='KEEP')

IF (NFPCT0 /= 0) THEN
  IF (.NOT.LDOVER) THEN

!           1.1  FINISH PREVIOUS STEP AND MAKE RESTART FILE IF NECESSARY

    WRITE(NULOUT,*) ' FIRST PART OF CPREP4 '
    IF (LDBACK) THEN
      IF (CDCONF(1:1) == '0') THEN
        CDCONF(1:1)='R'
      ELSEIF (CDCONF(1:1) == 'A') THEN
        CDCONF(1:1)='F'
      ELSE
        CDCONF(2:9)='00000000'
        CALL STEPO(CDCONF)
        CDCONF(1:1)='R'
      ENDIF
    ELSE
      IF (CDCONF(1:1) /= '0'.AND.CDCONF(1:1) /= 'A') THEN
        CDCONF(2:9)='00000000'
        CALL STEPO(CDCONF)
      ENDIF
    ENDIF
    INQUIRE(FILE=CFNPL,EXIST=LLEXIST)
    IF (LLEXIST) THEN
      IF (LARPEGEF) THEN
!       Remove file properly
        CLLEC='CADRE.INTERIM'
        CALL FAITOU(IREP,NPPPSH,.TRUE.,CFNPL,'OLD',.TRUE.,.TRUE.,1,1,INBARI,&
         &CLLEC)
        CALL LFIMST(IREP,NPPPSH,.FALSE.)
        CALL FAIRME(IREP,NPPPSH,'DELETE')
      ENDIF
    ENDIF

!              1.2  HORIZONTAL POST-PROCESSING

    IF (NFPINCR == 1) THEN
!           1st horizontal interpolation with bogussed state (increment=+1.)
      FPINCR=+_ONE_
      WRITE(NULOUT,FMT='('' NFPCT0 = '',I2,'' FPINCR = '',F4.1)')&
       &NFPCT0, FPINCR
    ENDIF
    CALL GRIDFPOS(.TRUE.,.TRUE.,.TRUE.,.TRUE.,&
     &NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
    IF (LFPSPLIT) THEN
      IMAXLOOP=MFP3DYN/NFPSPLIT + 1
      DO J=1,IMAXLOOP
        IF( J == IMAXLOOP ) THEN
          NFPSPLIT=MOD(MFP3DYN,NFPSPLIT)+MFP2DYN
        ENDIF
        IF (J /= 1) THEN
          CDCONF(1:1)='0'
        ENDIF
        WRITE(NULOUT,*) 'LOOP... J NFPSPLIT IMAXLOOP NFPTRSPLIT',&
         &J,NFPSPLIT,IMAXLOOP,NFPTRSPLIT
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
    IF (NFPINCR == 1) THEN
!           2nd horizontal interpolation with boundary conditions (increment=-1.)
      NFPCT0=NFPCT0+1
      IF (NFPCT0 == -1) THEN
        FPINCR=-_ONE_
        WRITE(NULOUT,FMT='('' NFPCT0 = '',I2,'' FPINCR = '',&
         &F4.1)') NFPCT0, FPINCR
        IF (.NOT.ALLOCATED(SPA3)) THEN
          CALL SUALSPA
        ENDIF
        IFILE=9
        CALL SUINIF(IFILE)
        CALL GRIDFPOS(.TRUE.,.TRUE.,.TRUE.,.TRUE.,&
         &NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
        CDCONF(1:1)='0'
        IF (LFPSPLIT) THEN
          IMAXLOOP=MFP3DYN/NFPSPLIT + 1
          DO J=1,IMAXLOOP
            IF( J == IMAXLOOP ) THEN
              NFPSPLIT=MOD(MFP3DYN,NFPSPLIT)+MFP2DYN
            ENDIF
            IF (J /= 1) THEN
              CDCONF(1:1)='0'
            ENDIF
            WRITE(NULOUT,*)&
             &'LOOP... J NFPSPLIT IMAXLOOP NFPTRSPLIT',&
             &J,NFPSPLIT,IMAXLOOP,NFPTRSPLIT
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
      ELSE
        CALL ABOR1('CPREP4 : INTERNAL ERROR NFPCT0')
      ENDIF
    ENDIF

!              1.3  GO TO OUTPUT GEOMETRY

    CALL NMICLOSE
#ifndef SX4 
    IF(LCRAYPVP) THEN
      CALL ENDIOS
    ENDIF
#endif
    IF(LFDBOP) THEN
      ISTAT=ICLOSEFDB(NFDBREF)
    ENDIF
    CALL MATCLOSE(2)
    NFPCT0=0
    LFPART2=NFPCT0 == 0
    CALL FREEMEM
    CALL CNT0
    NFPCT0=1
    LFPART2=NFPCT0 == 0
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
  CALL GRIDFPOS(.TRUE.,.TRUE.,.TRUE.,.TRUE.,NCFUFPB,NPHYFPB,NXFUFPB,.FALSE.)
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
    IINC=NINT(REAL(ISTEP,JPRB)*TSTEP/3600._JPRB)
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
    NFPCT0=1
    LFPART2=NFPCT0 == 0
    CALL FREEMEM
    CALL CNT0
  ELSE
    RETURN
  ENDIF

ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CPREP4
