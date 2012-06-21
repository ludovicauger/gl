      SUBROUTINE RDPINMI(KMODES,PFP,PFQ,PB,PLOW,PUP,PC,PDIAG)


      USE YOMCT0   , ONLY : LIOPIN
      USE YOMDIM   , ONLY : NCPEC    ,NCPEC2
      USE YOMNMIA  , ONLY : NVMODM
      USE YOMIOS   , ONLY : NIOPIN   ,NBLIOPI  ,NIOBFPI
      USE YOMPINB  , ONLY : RPINBUF  ,NSTAPINB

#ifdef DOC

!**** *RDPINMI*  - read in help arrays for implicit NMI

!     Purpose.
!     --------
!                 Reading in help arrays for implicit NMI

!**   Interface.
!     ----------
!        *CALL* *RDPINMI(...)

!        Explicit arguments :
!        --------------------
!                              KMODES: Number of vertical modes to be read

!        Implicit arguments :  None
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              MIO.... : MIO routines

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        M. HAMRUD      *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-02-08
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 97-07-07 L.Isaksen   Arrays distributed
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!***********************************************************
!**  ARRAYS ON THE T"NCMAX" OF THE REAL GEOGRAPHIC SPHERE **
!***********************************************************
      REAL PC(NCPEC2,NVMODM),PDIAG(NCPEC2,NVMODM)
      REAL PFP(NCPEC),PFQ(NCPEC)
      REAL PB(NCPEC2),PLOW(NCPEC2),PUP(NCPEC2)
      REAL ZBUF(((NCPEC2-1)/512+1)*512,NIOBFPI)
!      -----------------------------------------------------------------

!         1    READ OF HELP ARRAYS FOR IMPLICIT NMI SCHEME
!              --------------------------------------------

      IF (KMODES.GT.NVMODM) CALL ABOR1(
     &   'RDPINMI: ERROR IN *RDPINMI*, TOO MANY MODES REQUESTED')

      IF(LIOPIN) THEN
        IMAXRECS=5+2*NVMODM
        CALL MIOBUFR(NIOPIN,NIOBFPI,ZBUF,ZBUF,NBLIOPI)
        CALL MIOSREC(NIOPIN,-1,0,IMAXRECS,0,0)
      ENDIF

      IRLEN=((NCPEC-1)/512+1)*512
      IREC=1
      IF(LIOPIN) THEN
        IBUF=0
        CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        DO J=1,NCPEC
          PFP(J)=ZBUF(J,IBUF)
        ENDDO
        ICOUNT = MIODONE(NIOPIN,IREC)
      ELSE
        DO J=1,NCPEC
          PFP(J)=RPINBUF(NSTAPINB(IREC)+J)
        ENDDO
      ENDIF
      IREC=2
      IF(LIOPIN) THEN
        IBUF=0
        CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        DO J=1,NCPEC
          PFQ(J)=ZBUF(J,IBUF)
        ENDDO
        ICOUNT = MIODONE(NIOPIN,IREC)
      ELSE
        DO J=1,NCPEC
          PFQ(J)=RPINBUF(NSTAPINB(IREC)+J)
        ENDDO
      ENDIF

      IRLEN=((NCPEC2-1)/512+1)*512
      IREC=3
      IF(LIOPIN) THEN
        IBUF=0
        CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        DO J=1,NCPEC2
          PB(J)=ZBUF(J,IBUF)
        ENDDO
        ICOUNT = MIODONE(NIOPIN,IREC)
      ELSE
        DO J=1,NCPEC2
          PB(J)=RPINBUF(NSTAPINB(IREC)+J)
        ENDDO
      ENDIF
      IREC=4
      IF(LIOPIN) THEN
        IBUF=0
        CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        DO J=1,NCPEC2
          PLOW(J)=ZBUF(J,IBUF)
        ENDDO
        ICOUNT = MIODONE(NIOPIN,IREC)
      ELSE
        DO J=1,NCPEC2
          PLOW(J)=RPINBUF(NSTAPINB(IREC)+J)
        ENDDO
      ENDIF
      IREC=5
      IF(LIOPIN) THEN
        IBUF=0
        CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
        DO J=1,NCPEC2
          PUP(J)=ZBUF(J,IBUF)
        ENDDO
        ICOUNT = MIODONE(NIOPIN,IREC)
      ELSE
        DO J=1,NCPEC2
          PUP(J)=RPINBUF(NSTAPINB(IREC)+J)
        ENDDO
      ENDIF

      DO JK=1,KMODES
        IREC=IREC+1
        IF(LIOPIN) THEN
          IBUF=0
          CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
          DO J=1,NCPEC2
            PC(J,JK)=ZBUF(J,IBUF)
          ENDDO
          ICOUNT =MIODONE(NIOPIN,IREC)
        ELSE
          DO J=1,NCPEC2
            PC(J,JK)=RPINBUF(NSTAPINB(IREC)+J)
          ENDDO
        ENDIF
        IREC=IREC+1
        IF(LIOPIN) THEN
          IBUF=0
          CALL MIOREAD(NIOPIN,IREC,IRLEN,IBUF,'WAIT')
          DO J=1,NCPEC2
            PDIAG(J,JK)=ZBUF(J,IBUF)
          ENDDO
          ICOUNT = MIODONE(NIOPIN,IREC)
        ELSE
          DO J=1,NCPEC2
            PDIAG(J,JK)=RPINBUF(NSTAPINB(IREC)+J)
          ENDDO
        ENDIF
      ENDDO

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE RDPINMI
