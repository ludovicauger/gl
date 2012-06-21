      SUBROUTINE SUWFPDS


      USE YOMLUN   , ONLY : NULOUT
      USE YOMFPC   , ONLY : NFP2DF   ,NFPPHY   ,NFPCFU   ,NFPXFU   ,
     &            NFP3H    ,NFP3S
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)



!*       1. START UP
!           --------

      IPTR=0

!*       2. SUBDOMAIN POINTER
!           ---

      IPTR=IPTR+1
      MBOX=IPTR


!*       3. INDEXES
!           -------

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

!*       4. WEIGHTS
!           -------

      IPTR=IPTR+1
      MWSTD=IPTR
      IPTR=IPTR+11
      IF (NFP3H+NFP3S+NFP2DF+NFPPHY+NFPCFU+NFPXFU.GT.0) THEN
        IPTR=IPTR+1
        MWLSM=IPTR
        IPTR=IPTR+11
      ELSE
        MWLSM=-999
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
