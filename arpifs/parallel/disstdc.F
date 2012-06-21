      SUBROUTINE DISSTDC(KM,KNSMAX,KNCMAX,CDMAT,PSPEC)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTSTDC
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMOP    , ONLY : NADCIO

#ifdef DOC

!**** *DISSPEC*  - SEND OR RECEIVE MATDILA MATCONT        

!     Purpose.
!     --------
!           MATDILA MATCONT  file.

!**   Interface.
!     ----------
!        *CALL* *DISSPEC(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PSPEC((KNSMAX+1)*(KNCMAX+1))
      CHARACTER*7 CDMAT
      CHARACTER*11 CLNAME

      WRITE(NULOUT,'("DISTRIBUTE STRETCHED DATA FROM ARPEGE FILES")')

      WRITE(CLNAME,'(A,I4.4)') CDMAT,KM
      INQUIRE(FILE=CLNAME,EXIST=LLEXIST)

      IF (NADCIO(2,KM).EQ.MYPROC) THEN
        IF (.NOT.LLEXIST) THEN
          IMLEN= (KNSMAX+1-KM)*(KNCMAX+1-KM)
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            IB=NADCIO(1,KM)
            ISND = (IB-1) * NPROCA+ MYPROC
            ITAG=MTAGDISTSTDC+KM*NPROC+ISND
            CALL MPE_RECV(PSPEC,IMLEN,MREALT,-1,
     &       ITAG,0,0,0,ILEN,ISENDER,JTAG,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTDC : ERROR IN MPE_RECV')
            IF (ILEN.NE.IMLEN) THEN
              CALL ABOR1('DISSTDC: INVALID RECEIVE MESSAGE LENGHT')
            ENDIF
          ENDIF
        ENDIF

      ELSE

        IF (LLEXIST) THEN
          IB=NADCIO(1,KM)
          ISND = (IB-1) * NPROCA+ MYPROC
          IMLEN= (KNSMAX+1-KM)*(KNCMAX+1-KM)
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            ITAG=MTAGDISTSTDC+KM*NPROC+ISND
            CALL MPE_SEND(PSPEC,IMLEN,MREALT,
     &           NPRCIDS(ISND),ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTDC : ERROR IN MPE_SEND')
          ENDIF
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DISSTDC
