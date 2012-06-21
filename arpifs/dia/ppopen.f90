      SUBROUTINE PPOPEN(CDLFN)

!**** *PPOPEN*  - Open file for post processing

!     Purpose.
!     --------
!     Open file for post processing

!        Explicit arguments :     CDLFN - file name to open
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  PBOPEN -
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-10-14 

!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : MYPROC   ,NSTROUT  ,NOUTTYPE
      USE YOMIO    , ONLY : NPPFILES ,LPPTSF   ,NPPBUFL  ,NPPBUFH  ,
     &            NPPBUFS  ,NPPBUF2  ,NPPBUFA  ,CPPLFN   ,NPPOUTTYPE
      USE YOMCT0   , ONLY : CNMEXP
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      
      CHARACTER*(*) CDLFN
      CHARACTER*24 CLFN

!     ------------------------------------------------------------------




!     RETURN IF NON OUTPUT PROCESSOR

      IF( MYPROC.GT.NSTROUT ) RETURN


!     TRUNCATE FILENAME IF REQUIRED

      IF( LPPTSF )THEN
        CLFN=CDLFN
      ELSE
        IND=INDEX(CDLFN,CNMEXP(1:4))
        IF( IND.EQ.0 )THEN
          WRITE(NULOUT,'("PPOPEN: INVALID FILENAME - ",A)') CDLFN
          CALL ABOR1('PPOPEN: INVALID FILENAME')
        ENDIF
        CLFN=CDLFN(1:IND+3)
      ENDIF

!     CHECK IF FILE ALREADY OPEN

      LLOPEN=.FALSE.
      DO J=1,NPPFILES
        IF( NPPBUFS(J).EQ.1 .AND. CLFN.EQ.CPPLFN(J) )THEN
          LLOPEN=.TRUE.
          EXIT
        ENDIF
      ENDDO

!     IF FILE NOT OPEN, OPEN IT, OTHERWISE RETURN

      IF( .NOT.LLOPEN )THEN

!       FIRST FIND AN UNUSED BUFFER

        IBUF=0
        DO J=1,NPPFILES
          IF( NPPBUFS(J).EQ.0 )THEN
            IBUF=J
            EXIT
          ENDIF
        ENDDO
        IF( IBUF.EQ.0 )THEN
          WRITE(NULOUT,'("PPOPEN: OUT OF PP FILE BUFFERS, NPPFILES",
     &      " TOO SMALL - ",I2)')NPPFILES
          CALL ABOR1('PPOPEN: OUT OF PP FILE BUFFERS')
        ENDIF
        IF( NOUTTYPE.EQ.1 )THEN
          IF( MYPROC.EQ.1 )THEN
            CALL PBOPEN(IU,CLFN,'w',IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPOPEN: PROBLEM WITH PBOPEN OF FILE - ",
     &          A," IERR=",I6)')CLFN,IERR
              CALL ABOR1('PPOPEN: PROBLEM WITH PBOPEN')
            ENDIF
          ENDIF
        ELSEIF( NOUTTYPE.GE.3 .AND. NOUTTYPE.LE.6 )THEN
          IOP=2
          CALL MPE_OPEN(IU,IOP,CLFN(1:LEN_TRIM(CLFN)),IERR)
          IF( IERR.NE.0 )THEN
            WRITE(NULOUT,'("PPOPEN: PROBLEM WITH MPE_OPEN OF FILE - ",
     &        A," IERR=",I6)')CLFN,IERR
            CALL ABOR1('PPOPEN: PROBLEM WITH MPE_OPEN')
          ENDIF
        ELSE
          CALL ABOR1('PPOPEN: NOUTTYPE INVALID')
        ENDIF

!       INITIALISE BUFFER ITEMS

        CPPLFN(IBUF)=CLFN
        NPPOUTTYPE(IBUF)=NOUTTYPE
        NPPBUFL(IBUF)=0
        NPPBUFH(IBUF)=IU
        NPPBUFS(IBUF)=1
        NPPBUF2(IBUF)=1
        NPPBUFA(:,:,IBUF)=0
      ENDIF

      RETURN
      END SUBROUTINE PPOPEN
