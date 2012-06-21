      SUBROUTINE COMMFCE1(KDATE,KTIME,KNROWS,KNVARS,KLEVTYP,KLONE,
     &                    KFIELDS,KNLEVS,PLON0E,PLATE,PA,PB,
     &                    KMXLAT,KMXVAR,KMXLEV)

!**** *COMMFCE1* Communicates Forecast error grid parameters


!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *COMMFCE1(..) 

!        Explicit arguments : 
!        --------------------
!          KDATE, KTIME, KNROWS, KNVARS, KLEVTYP,
!          KLONE, KFIELDS, KNLEVS, PLON0E, PLATE,
!          PA, PB  - are all variables and arrays that are broadcasted

!          KMXLAT, KMXVAR, KMXLEV - dimensions

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original: 96-05-05 
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGFCE
      USE YOMMPI   , ONLY : MINTET   ,MREALT

      IMPLICIT LOGICAL (L)

      INTEGER KLONE(KMXLAT), KFIELDS(KMXVAR), KNLEVS(KMXVAR)
      REAL PA(KMXLEV,KMXVAR), PB(KMXLEV,KMXVAR)
      REAL PLON0E(KMXLAT), PLATE(KMXLAT)

      INTEGER ICOMBUF(5+KMXLAT+2*KMXVAR)
      REAL ZCOMBUF(2*KMXLAT+2*KMXLEV*KMXVAR)

      IF (NPROC.EQ.1) RETURN

!  Store data in communication buffers


      IOMASTER=1
      ITAG1=MTAGFCE
      ITAG2=ITAG1+1
      IBFLENI=SIZE(ICOMBUF)
      IBFLENR=SIZE(ZCOMBUF)

      IF (MYPROC.EQ.IOMASTER) THEN
        IPOS=1
        ICOMBUF(IPOS)=KDATE
        IPOS=IPOS+1
        ICOMBUF(IPOS)=KTIME
        IPOS=IPOS+1
        ICOMBUF(IPOS)=KNROWS
        IPOS=IPOS+1
        ICOMBUF(IPOS)=KNVARS
        IPOS=IPOS+1
        ICOMBUF(IPOS)=KLEVTYP
        IPOS=IPOS+1
        ICOMBUF(IPOS:IPOS+KMXLAT-1)=KLONE(:)
        IPOS=IPOS+KMXLAT
        ICOMBUF(IPOS:IPOS+KMXVAR-1)=KFIELDS(:)
        IPOS=IPOS+KMXVAR
        ICOMBUF(IPOS:IPOS+KMXVAR-1)=KNLEVS(:)
        IPOS=IPOS+KMXVAR

        IPOS=1
        ZCOMBUF(IPOS:IPOS+KMXLAT-1)=PLON0E(:)
        IPOS=IPOS+KMXLAT
        ZCOMBUF(IPOS:IPOS+KMXLAT-1)=PLATE(:)
        IPOS=IPOS+KMXLAT
        DO JLEV=1,KMXLEV
          ZCOMBUF(IPOS:IPOS+KMXVAR-1)=PA(JLEV,:)
          IPOS=IPOS+KMXVAR
        ENDDO
        DO JLEV=1,KMXLEV
          ZCOMBUF(IPOS:IPOS+KMXVAR-1)=PB(JLEV,:)
          IPOS=IPOS+KMXVAR
        ENDDO

        DO JROC=2,NPROC
          CALL MPE_SEND(ICOMBUF,IBFLENI,MINTET,NPRCIDS(JROC),ITAG1,0,0,
     &                  0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' COMMFCE1 : ERROR IN MPE_SEND')
          CALL MPE_SEND(ZCOMBUF,IBFLENR,MREALT,NPRCIDS(JROC),ITAG2,0,0,
     &                  0,IERR)
          IF (IERR.LT.0) CALL ABOR1(' COMMFCE1 : ERROR IN MPE_SEND')
        ENDDO
      ELSE
        CALL MPE_RECV(ICOMBUF,IBFLENI,MINTET,NPRCIDS(IOMASTER),ITAG1,0,
     &                0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' COMMFCE1 : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLENI) CALL ABOR1('COMMFCE1 : '//
     &     ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')
        CALL MPE_RECV(ZCOMBUF,IBFLENR,MREALT,NPRCIDS(IOMASTER),ITAG2,0,
     &                0,0,IMSGLEN,ISENDR,ITAGR,IERR)
        IF (IERR.LT.0) CALL ABOR1(' COMMFCE1 : ERROR IN MPE_RECV')
        IF (IMSGLEN.NE.IBFLENR) CALL ABOR1('COMMFCE1 : '//
     &     ' RECEIVED MESSAGE LENGTH OF WRONG SIZE')

!  Restore buffer data in proper variables or arrays

        IPOS=1
        KDATE=ICOMBUF(IPOS)
        IPOS=IPOS+1
        KTIME=ICOMBUF(IPOS)
        IPOS=IPOS+1
        KNROWS=ICOMBUF(IPOS)
        IPOS=IPOS+1
        KNVARS=ICOMBUF(IPOS)
        IPOS=IPOS+1
        KLEVTYP=ICOMBUF(IPOS)
        IPOS=IPOS+1
        KLONE(:)=ICOMBUF(IPOS:IPOS+KMXLAT-1)
        IPOS=IPOS+KMXLAT
        KFIELDS(:)=ICOMBUF(IPOS:IPOS+KMXVAR-1)
        IPOS=IPOS+KMXVAR
        KNLEVS(:)=ICOMBUF(IPOS:IPOS+KMXVAR-1)
        IPOS=IPOS+KMXVAR

        IPOS=1
        PLON0E(:)=ZCOMBUF(IPOS:IPOS+KMXLAT-1)
        IPOS=IPOS+KMXLAT
        PLATE(:)=ZCOMBUF(IPOS:IPOS+KMXLAT-1)
        IPOS=IPOS+KMXLAT
        DO JLEV=1,KMXLEV
          PA(JLEV,:)=ZCOMBUF(IPOS:IPOS+KMXVAR-1)
          IPOS=IPOS+KMXVAR
        ENDDO
        DO JLEV=1,KMXLEV
          PB(JLEV,:)=ZCOMBUF(IPOS:IPOS+KMXVAR-1)
          IPOS=IPOS+KMXVAR
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE COMMFCE1
