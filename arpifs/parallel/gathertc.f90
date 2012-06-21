      SUBROUTINE GATHERTC(KLEN,KDIM,PIN,KOWNI,POUT,KOWNO)

!**** SUBROUTINE GATHERTC - TIME CORR. OBS. ERRORS MESSGE PASSING

!     HEIKKI JARVINEN and ERIK ANDERSSON,  ECMWF        13/OCT/1997

!*    PURPOSE
!     -------

!       COMMUNICATE THE RELEVENT PARTS OF THE TC-ARRAYS.

!**   INTERFACE
!     ---------

!     ***CALL COMTC(KLEN,KDIM,PIN,KOWNI,POUT,KOWNO)
!     WHERE KLEN  = LENGTH OF ARRAYS
!           KDIM  = SECOND DIMENSION
!           PIN   = INPUT ARRAY
!           KOWNI = OWNERSHIP ON INPUT
!           POUT  = OUTPUT ARRAY
!           KOWNO = OWNERSHIP ON OUTPUT

!        GATHERTC IS CALLED BY COMTC

!**   EXTERNALS
!     ---------
!        MPE_BARRIER
!        MPE_RECV
!        MPE_SEND
!        ABOR1

!*    METHOD
!     ------
!     EACH PE SENDS THE INFORMATION IT HAS GOT, AS INDICATED BY KOWNI.
!     A GLOBAL VIEW IS BUILT ON PE NUMBER 1.
!     PE 1 SENDS TO EACH PE ONLY THOSE PARTS OF THE ARRAY THAT WILL
!     BE NEEDED ON EACH PE, AS INDICATED BY KOWNO.

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC
      USE YOMLUN   , ONLY : NULERR   ,NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMMPI   , ONLY : MREALT
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT NONE

      INTEGER, INTENT(IN)    :: KLEN,KDIM
      REAL,    INTENT(INOUT) :: PIN(KLEN,KDIM)
      REAL,    INTENT(OUT)   :: POUT(KLEN,KDIM)
      INTEGER, INTENT(IN)    :: KOWNI(KLEN),KOWNO(KLEN)

! LOCAL ARRAYS
      REAL ZBUF(KLEN*KDIM)

! LOCAL SCALARS
      INTEGER ITAGP,IRLN,ISOU,ITTT,IERR
     &       ,IC,IDESTI
     &       ,JIPR,J,JC
!*
!     ------------------------------------------------------------------

!        0.       PREPARATIONS
!                 ------------

!*          0.1   INITIALIZE LOCAL ARRAY

      ZBUF(:) = RMDI

!*          0.2   SYNCRONIZE

      CALL MPE_BARRIER(IERR)
      IF(IERR.LT.0) CALL ABOR1('GATHERTC: ERROR1 IN MPE_BARRIER')
!*
!     ------------------------------------------------------------------

!        1.       BUILD GLOBAL VIEW ON PE1
!                 ------------------------

!*          1.1   RECEIVE LOCAL CONTRIBUTIONS AT PE1

      ITAGP = 345671
      IF(MYPROC.EQ.1) THEN
        PRO_LOOP1: DO JIPR=2,NPROC
          CALL MPE_RECV(ZBUF,KLEN*KDIM,MREALT,NPRCIDS(JIPR)
     &                 ,ITAGP,0,0,0,IRLN,ISOU,ITTT,IERR)
          IF(IERR.LT.0) CALL ABOR1(' GATHERTC: ERROR1 IN MPE_RECV')
          IC=0
          DO J=1,KDIM
            DO JC=1,KLEN
              IF(KOWNI(JC).EQ.NPRCIDS(JIPR)) THEN
                IC=IC+1
                PIN(JC,J) = ZBUF(IC)
              ENDIF
            ENDDO
          ENDDO
!EA       WRITE(NULOUT,'('' MPE_RECV GATHERTC1 '',5I10)')
!EA  &      NPRCIDS(MYPROC),ITAGP,IRLN,ISOU,IC
          IF(IRLN.NE.IC) THEN
            WRITE(NULERR,*) ' IRLN.NE.IC: ',IRLN,IC
            CALL ABOR1('GATHERTC1: IRLN.NE.IC')
          ENDIF
        ENDDO PRO_LOOP1

!*          1.2   CHECK THAT NOTHING IS MISSING FROM GLOBAL VIEW ON PE1

        IF(ANY(PIN(:,:).EQ.RMDI)) THEN
          WRITE(NULERR,*) ' GATHERTC: SOME OF PIN IS MISSING! '
     S                 ,COUNT(PIN(:,:).EQ.RMDI),SIZE(PIN)
          CALL ABOR1('GATHERTC: MISSING IN PIN')
        ENDIF

!*          1.3   SEND LOCAL CONTRIBUTIONS TO PE1

      ELSE
        IC=0
        DO J=1,KDIM
          DO JC=1,KLEN
            IF(KOWNI(JC).EQ.NPRCIDS(MYPROC)) THEN
              IC=IC+1
              ZBUF(IC)=PIN(JC,J)
            ENDIF
          ENDDO
        ENDDO
        IDESTI=NPRCIDS(1)
        CALL MPE_SEND(ZBUF,IC,MREALT,IDESTI,ITAGP,0,0,0,IERR)
!EA     WRITE(NULOUT,'('' MPE_SEND GATHERTC1 '',4I10)')
!EA  &        NPRCIDS(MYPROC),ITAGP,IC,IDESTI
        IF(IERR.LT.0) CALL ABOR1('GATHERTC: ERROR1 IN MPE_SEND')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       SEND RELEVANT BITS TO OTHER PEs
!                 -------------------------------

!*          2.1    SYNCRONIZE

      CALL MPE_BARRIER(IERR)
      IF(IERR.LT.0) CALL ABOR1('GATHERTC: ERROR2 IN MPE_BARRIER')

!*          2.2    BROADCAST THE OUTPUT ARRAYS FROM PE1

      ITAGP = ITAGP + 100
      IF(MYPROC.EQ.1) THEN
        PRO_LOOP2: DO JIPR=2,NPROC
          IDESTI=NPRCIDS(JIPR)
          IC=0
          DO J=1,KDIM
            DO JC=1,KLEN
              IF(KOWNO(JC).EQ.IDESTI) THEN
                IC=IC+1
                ZBUF(IC)=PIN(JC,J)
              ENDIF
            ENDDO
          ENDDO
          CALL MPE_SEND(ZBUF,IC,MREALT,IDESTI,ITAGP,0,0,0,IERR)
!EA       WRITE(NULOUT,'('' MPE_SEND GATHERTC2 '',4I10)')
!EA  &          NPRCIDS(MYPROC),IC,IDESTI,ITAGP
          IF(IERR.LT.0) CALL ABOR1('GATHERTC : ERROR2 IN MPE_SEND')
        ENDDO PRO_LOOP2

!*          2.3    ON PE1 COPY TO OUTPUT ARRAY

        DO J=1,KDIM
          DO JC=1,KLEN
            IF(KOWNO(JC).EQ.NPRCIDS(MYPROC)) THEN
              POUT(JC,J)=PIN(JC,J)
            ENDIF
          ENDDO
        ENDDO

!*          2.4    RECEIVE THE OUTPUT ARRAYS AT THE OTHER PROCESSORS

      ELSE
        CALL MPE_RECV(ZBUF,KLEN*KDIM,MREALT,NPRCIDS(1)
     &               ,ITAGP,0,0,0,IRLN,ISOU,ITTT,IERR)
        IF(IERR.LT.0) CALL ABOR1('GATHERTC: ERROR2 IN MPE_RECV')
        IC=0
        DO J=1,KDIM
          DO JC=1,KLEN
            IF(KOWNO(JC).EQ.NPRCIDS(MYPROC)) THEN
              IC=IC+1
              POUT(JC,J)=ZBUF(IC)
            ENDIF
          ENDDO
        ENDDO
        IF(IRLN.NE.IC) THEN
          WRITE(NULERR,*) ' IRLN.NE.IC: ',IRLN,IC
          CALL ABOR1('GATHERTC2: IRLN.NE.IC')
        ENDIF
!EA     WRITE(NULOUT,'('' MPE_RECV GATHERTC2 '',5I10)')
!EA  &        NPRCIDS(MYPROC),ITAGP,IRLN,ISOU,IC
      ENDIF

      RETURN
      END SUBROUTINE GATHERTC
