      SUBROUTINE SU1DSSMI (NMXLEN,KIO,KMODLEV)
C
C     PURPOSE.
C     --------
C     SET UP ROUTINE FOR SSM/I-1DVAR FOR IFS
C
C     AUTHOR.
C     -------
C     L.Phalippou 05/07/96
C     E.Gerard    15/01/98 bias correction
C     E.Gerard    01/04/98 namelist NAMTCWV 
C     E.Gerard    30/07/98 use of two or more satellite ids
C     E.Gerard    24/11/98 switch to SSM/I retrieval mode (KMODEDV)
C                          and debugging option (KDEBUG) in namelist NAMTCWV
C     E.Gerard    05/05/99 initialisation of new elements of NAMTCWV
C
C     MODIFICATIONS.
C     --------------
C
C     INTERFACE.
C     ----------
C INPUT:
C NMXLEN  : MAXIMUM NUMBER OF OBSERVATIONS
C KIO     : AVAILABLE FORTRAN LOGICAL UNIT FOR IO
C KMODLEV : NUMBER OF MODEL LEVELS
C
C..................................................................
C
      USE YOMCHAN
      USE YOMTCWV
      USE YOMLUN   , ONLY : NULNAM
       
      IMPLICIT NONE

      EXTERNAL SSEAGEO, SARTTVI, SETCOV
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfcon.h"
#include "dimens.h"
#include "level.h"
#include "modtb.h"
#include "covar.h"
#include "debug.h"
#include "satcos.h"
#include "scale.h"
#include "dvmode.h"
#include "e04lbfpar.h"
#include "tbbias.h"
#include "files.h"
#include "namtcwv.h"
#include "Sseapar.h"
#include "obs.h"
C
C     Interface     
      INTEGER NMXLEN, KIO, KMODLEV
C      
C     Local
      INTEGER ISAT, I, IERR
      INTEGER IDSAT(JPNSAT)
      DATA IDSAT / JPNSAT*1 /
C
C....................................................................
C
C     Initialise the SSM/I TCWV / WSP parameters (namelist NAMTCWV)
C     *************************************************************
C
      KDEBUG   = -1
      KMODEDV  =  1
      RSLOPE   =  1.
      ROFFSET  =  0.
      RA_TPW   =  7.272727E-02
      RB_TPW   =  5.
      RC_TPW   =  2.
      RA_WSP   =  3.3173
      RB_WSP   = -0.1892
      RC_WSP   =  0.0038
      L241     = .TRUE.
      L242     = .TRUE.
      L243     = .TRUE.
      L244     = .TRUE.
      L245     = .TRUE.
      L246     = .TRUE.
      L247     = .TRUE.
      L1022    = .TRUE.
      CALL POSNAM(NULNAM,'NAMTCWV')
      READ(NULNAM,NAMTCWV)
C
C     Fill in the internal namelist parameters
C     ****************************************
C
      DEBUG=KDEBUG
      MODEDV=KMODEDV
C
C     CHECK CONSISTENCY BETWEEN 1DVAR DIMENSION AND RT DIMENSION
C     **********************************************************
C
      IF (JPFIXL.NE.JPLEV) THEN
        WRITE (6,*) '***SU1DSSMI: JPFIXL.NE.JPLEV ... PROGRAM STOP'
        WRITE (6,*) 'JPFIXL,JPLEV: ',JPFIXL,JPLEV
        STOP
      ENDIF  
      IF (JPCHAN.NE.JPCH) THEN
        WRITE (6,*) '***SU1DSSMI: JPCHAN.NE.JPCH ... PROGRAM STOP'
        WRITE (6,*) 'JPCHAN,JPCH: ',JPCHAN,JPCH
        STOP
      ENDIF
      IF (JPCHAN.LT.NCHAN) THEN
        WRITE (6,*) '***SU1DSSMI: JPCHAN.LT.NCHAN ... PROGRAM STOP'
        WRITE (6,*) 'JPCHAN,NCHAN: ',JPCHAN,NCHAN
        STOP
      ENDIF
      IF (JPFVEC.LT.NMXLEN) THEN
        WRITE (6,*) '***SU1DSSMI: JPFVEC.LT.NMXLEN... PROGRAM STOP'
        WRITE (6,*) 'JPFVEC,NMXLEN: ',JPFVEC,NMXLEN
        STOP
      ENDIF
      IF (JPFVECX.LT.NMXLEN) THEN
        WRITE (6,*) '***SU1DSSMI: JPFVECX.LT.NMXLEN... PROGRAM STOP'
        WRITE (6,*) 'JPFVECX,NMXLEN: ',JPFVECX,NMXLEN
        STOP
      ENDIF
C
C     SET UP NUMBER OF MODEL LEVELS
C     *****************************
C
      JPNMDL=KMODLEV
C
C     SET UP FILE NAMES
C     *****************
C
      FILCOVB    = 'FILCOVB'
      IF (NCHAN.EQ.7) THEN
        FILCOVO  = 'FILCOVO_SSMI'
        FILBIASO = 'FILBIASO_SSMI'
        FILCMIX  = 'FILCMIX_SSMI'
        FILCWAT  = 'FILCWAT_SSMI'
      ELSE IF (NCHAN.EQ.9) THEN
        FILCOVO  = 'FILCOVO_TMI'
        FILBIASO = 'FILBIASO_TMI'
        FILCMIX  = 'FILCMIX_TMI'
        FILCWAT  = 'FILCWAT_TMI'
      ELSE
        WRITE(6,*)'***SU1DSSMI: FILE NAMES UNDEFINED FOR NCHAN= ',NCHAN
      ENDIF
C     
C     SET UP SCALING OF CONTROL VARIABLE
C     **********************************
C
      DO I=1,JPNX
       SCAX(I)=1.
       XOFF(I)=0.
      ENDDO
C      
C     SET UP MINIMIZATION (E04LBE) PARAMETERS
C     ***************************************
C
      NIMPRES=1
      NSIM=20
      ETA=0.95
      DXMIN=1.E-3
      DF1=1.E6
      
C     BOUNDS OF THE CONTROL VARIABLES     
C     *******************************
C
      NIBOUND=0
      DO I=1,JPNX
        RLBOUND(I)= -1.E6
        RUBOUND(I)=  1.E6
      ENDDO
      RLBOUND(JPNXQ+1)=(0.1+XOFF(JPNXQ+1))/SCAX(JPNXQ+1)
      RLBOUND(JPNXQ+2)=(0.0001+XOFF(JPNXQ+2))/SCAX(JPNXQ+2)
C
C     Initialization for RTSSMI
C     *************************
C
      CALL SARTTVI(KIO,IERR,IDSAT,1)
      IF (IERR.NE.0) THEN
        PRINT*,'*** SU1DSSMI : ERROR IN ARTTVI ', IERR
        STOP
      ENDIF
C
C
C     Initialize water vapour saturation constraint flag
C     **************************************************
C
      LADDSAT=.TRUE.
C
C     Initialize sea surface geometry      
C     *******************************
C
      CALL SSEAGEO(IERR)
C 
C     Set the background error + obs covariance matrices
C     **************************************************
C
      CALL SETCOV (KIO)
C
C     READ OBS/RT BIASES
C     ******************
C
      OPEN (KIO,FILE=FILBIASO,FORM='FORMATTED',STATUS='OLD')
      READ (KIO,*)
      ISAT=0
 1    ISAT=ISAT+1
      READ (KIO,'(I4,9F7.2)',END=2)
     .      KIDSAT(ISAT),(TBCORRN(ISAT,I),I=1,NCHAN)
      GOTO 1
 2    CLOSE(KIO)
      NBSATID=ISAT-1
   
      IF (DEBUG.GE.2) THEN
        DO ISAT=1,NBSATID
          WRITE(6,'(A15,1X,I4,9F7.2)')
     .    'BIAS CORRECTION',
     .    NBSATID,(TBCORRN(ISAT,I),I=1,NCHAN)
        ENDDO
      ENDIF
C

      RETURN
      END

