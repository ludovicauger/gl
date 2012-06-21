      SUBROUTINE SUWFPDS


      USE YOMLUN   , ONLY : NULOUT
      USE YOMFPC   , ONLY : NFP2DF   ,NFPPHY   ,NFPCFU   ,NFPXFU   ,
     &            NFP3H    ,NFP3S
      USE YOMFPG   , ONLY : LFPOSHOR, LFPOSBUF
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMPHY   , ONLY : LMPHYS
      USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,
     &            MILOS    ,MILONN   ,MILOSS   ,MWSTD    ,MWLSM

#ifdef DOC

!**** *SUWFPDS*  - INITIALIZE FULL-POS WORKING FIELDS DESCRIPTORS

!     PURPOSE.
!     --------
!        INITIALIZE THE DESCRIPTORS OF THE WORKING FIELDS NEEDED FOR HORIZONTAL
!        POST-PROCESSING

!**   INTERFACE.
!     ----------
!       *CALL* *SUWFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMWFPDS

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-08-13 R. El Khatib (cleanups)
!        Modified : 98-08-28 R. El Khatib (no LSM if adiabatic pp)
!        Modified : 98-08-28 R. El Khatib  LFPOSHOR, LFPOSBUF
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)



!*       1. START UP
!           --------

      IW=12

      IPTR=0
      MBOX=-999
      MILA=-999
      MILON=-999
      MILOS=-999
      MILONN=-999
      MILOSS=-999
      MWSTD=-999
      MWLSM=-999
   

!*       2. SUBDOMAIN POINTER
!           -----------------

      IF (LFPOSHOR) THEN
        IPTR=IPTR+1
        MBOX=IPTR
      ENDIF


!*       3. INDEXES
!           -------

      IF (LFPOSBUF) THEN
        IPTR=IPTR+1
        MILA=IPTR
        IPTR=IPTR+1
        MILON=IPTR
        IPTR=IPTR+1
        MILOS=IPTR
        IPTR=IPTR+1
        MILONN=IPTR
        IPTR=IPTR+1
        MILOSS=IPTR
      ENDIF

!*       4. WEIGHTS
!           -------

      IF (LFPOSBUF) THEN
        IPTR=IPTR+1
        MWSTD=IPTR
        IPTR=IPTR+IW-1
        IF ((LMPHYS.OR.LEPHYS).AND.LFPOSHOR) THEN
          IF (NFP3H+NFP3S+NFP2DF+NFPPHY+NFPCFU+NFPXFU.GT.0) THEN
            IPTR=IPTR+1
            MWLSM=IPTR
            IPTR=IPTR+IW-1
          ENDIF
        ENDIF
      ENDIF

!*       5. TOTAL NUMBER OF FIELDS
!           ----------------------

      NWFPOS=IPTR

!*       6. PRINT FINAL VALUES
!           ------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMWFPDS'')')
      WRITE(UNIT=NULOUT,FMT='('' NWFPOS = '',I2,'' MBOX = '',I4,
     &     '' MILA = '',I4,'' MILON = '',I4,'' MILOS  = '',I4,
     &     '' MILONN = '',I4,'' MILOSS = '',I4)')
     &     NWFPOS,MBOX,MILA,MILON,MILOS,MILONN,MILOSS
      WRITE(UNIT=NULOUT,FMT='('' MWSTD = '',I4,'' MWLSM = '',I4)')
     &     MWSTD,MWLSM

      RETURN
      END SUBROUTINE SUWFPDS
