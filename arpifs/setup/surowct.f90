      SUBROUTINE SUROWCT(KST,KEND,KEXTRA,KSTROW,KENDROW)


      USE YOMDIM   , ONLY : NDGSAL
      USE YOMSC2   , ONLY : NSLBR    ,NSLBCT

#ifdef DOC

!**** *SUROWCT*  - SETUP FIRST AND LAST ROW INDEXES FOR SCANNING CONTROL

!     PURPOSE.
!     --------
!        TO SET UP FIRST AND LAST ROW INDEXES IN EACH PACKET

!**   INTERFACE.
!     ----------
!       *CALL* *SUROWCT*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KST     : FIRST USER'S ROW
!        KEND    : LAST USER'S ROW
!        KEXTRA  : NUMBER OF EXTRA ROWS FOR USER'S CONTROL
!        KSTROW  : FIRST ROW FOR EACH PACKET 
!        KENDROW : LAST ROW FOR EACH PACKET

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!      Original : 98-07-30
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      INTEGER, INTENT(IN)  :: KST,KEND,KEXTRA
      INTEGER, INTENT(OUT) :: KSTROW(NDGSAL:NSLBR),KENDROW(NDGSAL:NSLBR)

!     ------------------------------------------------------------------

!*       1.    FIND FIRST AND LAST ROW
!              -----------------------

      DO JSLBR=NDGSAL,NSLBR
        KSTROW (JSLBR)=MAX(KST ,NSLBCT(1,JSLBR))-KEXTRA
        KENDROW(JSLBR)=MIN(KEND,NSLBCT(2,JSLBR))
      ENDDO
      IF (KEXTRA.NE.0) THEN
        DO JSLBR=NDGSAL,NSLBR
          IF (KENDROW(JSLBR).EQ.KEND) THEN
            KENDROW(JSLBR)=KEND+KEXTRA
          ENDIF
        ENDDO
      ENDIF

! -------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUROWCT
