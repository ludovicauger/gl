      SUBROUTINE GETMINI

!***  *GETMINI* get starting point of minimisation.

!**   Purpose.
!     --------
!     this routine reads in the control variable.

!**   Interface.
!     *CALL* *GETMINI* from CVA1

!        Explicit arguments :
!        --------------------
!        none.

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-04
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-10-11 by F.Rabier  : do not use MIO if not on Cray
!        Modified 96-10-15 by F.Rabier  : move read tbmin to suhess
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NPROMA   ,NFLSUR   ,NSPEC2   ,
     &            NS3D     ,NS2D
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NSTOP    ,NPROC    ,
     &            LCRAYPVP  ,LELAM
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMDPHY  , ONLY : NGPP     ,NVPD
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMNMIA  , ONLY : NITNMI   ,LNMIRQ
      USE YOMVAR   , ONLY : NUPTRA   ,LTRREF
      USE YOMCVA   , ONLY : NVADIM   ,VAZX
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVWRK  , ONLY : CFVWRK   ,NPCKFTR  ,NEXPBTR
      USE YOMIOS   , ONLY : LTRACEIO ,NIOTRFN
      USE YOMSC2   , ONLY : NSLBR
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG
      USE YOMMSC   , ONLY : NREALEN
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGGETM

      IMPLICIT LOGICAL(L)


      CHARACTER CLTIME*8
      CHARACTER CLUPTRA*2
      CHARACTER CLFN*128
      REAL,ALLOCATABLE ::  ZBUF(:)
      INTEGER LOC
      INTERFACE
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1   DEFINE FILE NAME.
!           --------------------

      IF(.NOT.LNMIRQ) THEN
        ISTEP=NSTART
      ELSE
        ISTEP=NSTART-NITNMI
      ENDIF
      IF(ISTEP.GE.0) THEN
        WRITE(CLTIME,'(''+'',I7.7)') ISTEP
      ELSE
        WRITE(CLTIME,'(''-'',I7.7)') -ISTEP
      ENDIF
      WRITE(CLUPTRA,'(I2.2)') NUPTRA-1

      I1=INDEX(CFVWRK,' ')-1
      IF(LTRREF) THEN
        CLFN=CFVWRK(1:I1)//'/tref'//CLTIME
      ELSEIF(NCONF.EQ.131)THEN
        CLFN=CFVWRK(1:I1)//'/traj'//CLUPTRA//CLTIME
      ELSE
        CLFN=CFVWRK(1:I1)//'/traj'//CLTIME
      ENDIF
      PRINT*,' IN GETMINI CLFN = ',CLFN
!     ------------------------------------------------------------------

!*    2.  OPEN FILES AND READ IN CONTROL VARIABLE WITH MIO
!     ----------------------------------------------------

      IF(LCRAYPVP.AND.NTRAJE.NE.0) THEN


!*       2.1   DEFINE BUFFER LENGTH AND OPEN FILE
!              ----------------------------------
        IBLEN=((NS3D*NSPEC2*NFLSUR+NS2D*NSPEC2+
     &   (NSLBR-NDGSA+1)*NPROMA*(NGPP+NVPD)-1)/512+1)*512
        ALLOCATE(ZBUF(IBLEN))

        IMAXRECS=2
        IUSERS  =1
        CALL MIOOPEN(CLFN,IIOTRAJ,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(IIOTRAJ,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(IIOTRAJ,-1,0,IMAXRECS,0,0)

!*       2.2   READ  CONTROL VARIABLE.
!              ----------------------

        IF(NUPTRA.GT.0) THEN
          IREC=2
          ILEN=0
          IB=LOC(ZBUF)
          CALL MIOREAD(IIOTRAJ,IREC,ILEN,IB,'WAIT')
          CALL MIOCLOSE(IIOTRAJ,'KEEP')
        ENDIF


!*       2.3 GET THE FULL WORK FILE(TRAJECTORY).
!            ----------------------------------

        IMAXRECS=NSTOP-NSTART+NITNMI+2
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOTRFN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOTRFN,-1,0,IMAXRECS,0,0)

!*       2.4 FILL THE CONTROL VARIABLE.
!            --------------------------

        IF(NUPTRA.GT.0) THEN
          CALL CHAVAR
          IPACK=NPCKFTR
          IEXPB=NEXPBTR
          ISTA=1
          IWRDS=NS3D*NSPEC2*NFLSUR
          CALL EMPTB(IWRDS,SPA3,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
          IWRDS=NS2D*NSPEC2
          CALL EMPTB(IWRDS,SPA2,ZBUF,IBLEN,ISTA,IPACK,IEXPB)
          IF (LELAM) THEN
            CALL ECAININ(NVADIM,VAZX)
          ELSE
            CALL CAININ(NVADIM,VAZX)
          ENDIF
        ENDIF

        DEALLOCATE(ZBUF)

!     ------------------------------------------------------------------

!*    3.  OPEN FILES AND READ IN CONTROL VARIABLE WITHOUT MIO
!     -------------------------------------------------------

      ELSEIF(.NOT.LCRAYPVP) THEN

!*       3.1   OPEN FILE
!              ---------
        IOMASTER=MIN(1,NPROC)
        IF(MYPROC.EQ.IOMASTER) THEN
          IRET=0
          CALL PBOPEN(ICNTV,CLFN,'R',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub GETMINI: 
     &                           PBOPEN FAILED on '',A)') CLFN
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('GETMINI: PBOPEN FAILED')
          ENDIF


!*       3.2   READ  CONTROL VARIABLE.
!              ----------------------
          IDIMR=NVADIM*NREALEN
          CALL PBREAD2(ICNTV,VAZX,IDIMR,IERR)
          IF(IERR.LT.0) THEN
            WRITE(NULOUT,'('' >> Sub GETMINI: 
     &       PBREAD2 FAILED on '',A20)') CLFN
            WRITE(NULOUT,'(''              IERR='',I10)') IERR
            CALL ABOR1('GETMINI: PBREAD2 FAILED')
          ELSEIF(IERR.NE.IDIMR) THEN
            WRITE(NULOUT,'('' >> Sub GETMINI:
     &       PBREAD2 inconsistent on '',A20)') CLFN
            WRITE(NULOUT,'('' nb of bytes read in='',I10)') IERR
            WRITE(NULOUT,'('' nb of bytes asked for='',I10)') IDIMR
            CALL ABOR1('GETMINI: PBREAD2 FAILED')
          ENDIF
        ENDIF


!*       3.3   MESSAGE PASSING FOR CONTROL VARIABLE
!              ------------------------------------
        IF (NPROC.GT.1) THEN
          ITAG1=MTAGGETM
          IF (MYPROC.EQ.IOMASTER) THEN

            DO JROC=1,NPROC-1
              IROC=MYSENDG(JROC)
              CALL MPE_SEND(VAZX,NVADIM,MREALT,NPRCIDS(IROC),ITAG1,0,
     &         0,0,IERR)
              IF (IERR.LT.0) CALL ABOR1('GETMINI: ERROR IN MPE_SEND')
            ENDDO
          ELSE
            CALL MPE_RECV(VAZX,NVADIM,MREALT,NPRCIDS(IOMASTER),ITAG1,
     &       0,0,0,IMSGLEN,ISENDR,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1(' GETMINI : ERROR IN MPE_RECV')
            IF (IMSGLEN.NE.NVADIM) CALL ABOR1(' GETMINI : '//
     &       ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
          ENDIF
        ENDIF

!*       3.4   CLOSE FILE
!              ---------
        IF(MYPROC.EQ.IOMASTER) THEN
          IRET=0
          CALL PBCLOSE(ICNTV,IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub GETMINI: 
     &                           PBCLOSE FAILED on '',A20)') CLFN
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('GETMINI: PBCLOSE FAILED')
          ENDIF
        ENDIF

      ELSE

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GETMINI



