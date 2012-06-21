      SUBROUTINE DISSTRO(KN,KNSMIN,KNSMAX,PRCLU,PRICLU)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMTAG   , ONLY : MTAGDISTSTRO
      USE YOMMPI   , ONLY : MREALT
      USE YOMOP    , ONLY : NAROIO

#ifdef DOC

!**** *DISSTRO*  - SEND OR RECEIVE MATROTC     

!     Purpose.
!     --------
!           MATROTC  file.

!**   Interface.
!     ----------
!        *CALL* *DISSTRO(.....)*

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
!        Original : 96-01-01

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PRCLU
     &   ((KNSMAX+1)*(KNSMAX+2)/2-(KNSMAX-KNSMIN)*(KNSMAX-KNSMIN+1)/2)
      REAL PRICLU
     &   ((KNSMAX  )*(KNSMAX+1)/2-(KNSMAX-KNSMIN)*(KNSMAX-KNSMIN+1)/2)
      CHARACTER*11 CLNAME

      WRITE(NULOUT,'("READ MATROTC DATA FROM ARPEGE FILES")')

      WRITE(CLNAME,'(A,I4.4)') 'MATROTC',KN
      INQUIRE(FILE=CLNAME,EXIST=LLEXIST)

      INVALR=(KN+1)*(KN+2)/2-MAX(0,KN-KNSMIN)*MAX(0,KN-KNSMIN+1)/2
      INVALI= KN   *(KN+1)/2-MAX(0,KN-KNSMIN)*MAX(0,KN-KNSMIN+1)/2

      IF (NAROIO(2,KN).EQ.MYPROC) THEN
        IF (.NOT.LLEXIST) THEN
          IMLEN= INVALR
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            IB=NAROIO(1,KN)
            ISND = (IB-1) * NPROCA+ MYPROC
            ITAG=MTAGDISTSTRO+KN*NPROC+ISND
            CALL MPE_RECV(PRCLU,IMLEN,MREALT,-1,
     &           ITAG,0,0,0,ILEN,ISENDER,JTAG,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTRO : ERROR IN MPE_RECV')
            IF (ILEN.NE.IMLEN) THEN
              CALL ABOR1('DISSTRO: INVALID RECEIVE MESSAGE LENGHT')
            ENDIF
          ENDIF
          IMLEN= INVALI
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            IB=NAROIO(1,KN)
            ISND = (IB-1) * NPROCA+ MYPROC
            ITAG=MTAGDISTSTRO+KN*NPROC+ISND+1
            CALL MPE_RECV(PRICLU,IMLEN,MREALT,-1,
     &           ITAG,0,0,0,ILEN,ISENDER,JTAG,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTRO : ERROR IN MPE_RECV')
            IF (ILEN.NE.IMLEN) THEN
              CALL ABOR1('DISSTRO: INVALID RECEIVE MESSAGE LENGHT')
            ENDIF
          ENDIF
        ENDIF

      ELSE

        IF (LLEXIST) THEN
          IB=NAROIO(1,KN)
          ISND = (IB-1) * NPROCA+ MYPROC
          IMLEN= INVALR
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            ITAG=MTAGDISTSTRO+KN*NPROC+ISND
            CALL MPE_SEND(PRCLU,IMLEN,MREALT,
     &           NPRCIDS(ISND),ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTRO : ERROR IN MPE_SEND')
          ENDIF
          IMLEN= INVALI
          IF (IMLEN.GT.0.AND.NPROC.GT.1) THEN
            ITAG=MTAGDISTSTRO+KN*NPROC+ISND+1
            CALL MPE_SEND(PRICLU,IMLEN,MREALT,
     &           NPRCIDS(ISND),ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DISSTRO : ERROR IN MPE_SEND')
          ENDIF
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE DISSTRO
