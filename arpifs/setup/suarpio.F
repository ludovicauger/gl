      SUBROUTINE SUARPIO(KIND)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : LSPLITOUT,NSTRIN   ,NSTROUT
      USE YOMCT0   , ONLY : NPROC    ,LOUTPUT
      USE YOMOP    , ONLY : NASPIO   ,NAGDIO   ,MAXFIELD

#ifdef DOC

!**** *SUARPIO*  - INITIALIZE ARPEGE INPUT-OUTPUT

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *SUARPIO*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original: 96-01-26

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      LOGICAL        :: LLFRSTIN=.TRUE.
      LOGICAL        :: LLFRSTOUT=.TRUE.

!-----------------------------------------------------------------------

      IF (.NOT.ALLOCATED(NASPIO)) THEN
        ALLOCATE(NASPIO(1,MAXFIELD))
        WRITE(NULOUT,9990) 'NASPIO   ',SIZE(NASPIO),SHAPE(NASPIO)
      ENDIF
      IF (.NOT.ALLOCATED(NAGDIO)) THEN
        ALLOCATE(NAGDIO(1,MAXFIELD))
        WRITE(NULOUT,9990) 'NAGDIO   ',SIZE(NAGDIO),SHAPE(NAGDIO)
      ENDIF

!-----------------------------------------------------------------------

      IF (KIND.EQ.1 .AND. LLFRSTIN) THEN         ! INPUT

        ISTR=NSTRIN
        ISTR=MIN(NSTRIN,NPROC)
        IF (ISTR.LE.0) THEN
          ISTR=NPROC
        ENDIF
        NSTRIN=ISTR
        WRITE(NULOUT,*) 'INPUT STREAMS = ',NSTRIN
        LLFRSTIN=.FALSE.

      ELSEIF (KIND.EQ.2 .AND. LLFRSTOUT) THEN   ! OUTPUT

        IF (LSPLITOUT) THEN
           CALL ABOR1('LSPLITOUT NOT IMPLEMENTED')
        ELSE
          NSTROUT = 1
        ENDIF
        WRITE(NULOUT,*) 'LSPLITOUT = ',LSPLITOUT
        WRITE(NULOUT,*) 'OUPUT STREAMS = ',NSTROUT
        LLFRSTOUT=.FALSE.

      ENDIF


      NASPIO=-999
      NAGDIO=-999

      IF (KIND.EQ.1) THEN   ! INPUT

        DO J=1,MAXFIELD
          NASPIO(1,J)=MOD(J-1,NSTRIN)+1
          NAGDIO(1,J)=MOD(J-1,NSTRIN)+1
        ENDDO

      ELSE                  ! OUTPUT

        DO J=1,MAXFIELD
          NASPIO(1,J)=MOD(J-1,NSTROUT)+1
          NAGDIO(1,J)=MOD(J-1,NSTROUT)+1
        ENDDO

      ENDIF


      IF (LOUTPUT) THEN
        WRITE(NULOUT,*) 'NASPIO'
        WRITE(NULOUT,'(15(1X,I4))') NASPIO
        WRITE(NULOUT,*) 'NAGDIO'
        WRITE(NULOUT,'(15(1X,I4))') NAGDIO
      ENDIF


!-----------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUARPIO
