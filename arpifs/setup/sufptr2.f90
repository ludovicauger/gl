      SUBROUTINE SUFPTR2


      USE YOMLUN   , ONLY : NULOUT
      USE YOMAFN   , ONLY : CNACOT   ,CNDPAT
      USE YOMFPC   , ONLY : CFPPHY   ,NFP2DF   ,NFPPHY   ,NFPXFU   ,
     &            NFP3H    ,NFP3S    ,LTRACEFP ,NFPCLI
      USE YOMFPG   , ONLY : LFPOSHOR
      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS

#ifdef DOC

!**** *SUFPTR2*  - POST-PROCESSING SETUP POINTERS OF BUFFER #2 -

!     PURPOSE.
!     --------
!        To compute the pointers and number of fields in auxilary
!        fullpos buffer.
!        Static control of this buffer ; improvment will consist in a 
!        dynamic control.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPTR2*

!        EXPLICIT ARGUMENTS
!        ------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS.

!     EXTERNALS.
!     ----------
!        NONE.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original : 98-10-08 from SUFPSC2B
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS
!              ---------------------------

      NFPVT0=0
      MATS0=-999
      MAHS0=-999
      MATSI=-999
      MASDO=-999
      MADOU=-999
      MADOV=-999
      MAACT=-999
      MAFIS=-999


!*       2.  COMPUTE POINTERS AND RESULTING DIMENSION
!            ----------------------------------------

!     ****** simplified computation of NFPVT0 ***********

      IF (NFPCLI.GE.1) THEN
!       Interpolated orography
        NFPVT0=NFPVT0+1
        MAFIS=NFPVT0
      ENDIF

      IF (LMPHYS.OR.LEPHYS) THEN
        IF (NFPCLI.EQ.0) THEN
!         Interpolated land-sea mask
          NFPVT0=NFPVT0+1
          MAACT=NFPVT0
        ENDIF
        IF (NFPCLI.LE.1.AND.LFPOSHOR) THEN
          DO JFLD=1,NFPPHY
            IF (CFPPHY(JFLD).EQ.CNDPAT.OR.CFPPHY(JFLD).EQ.CNACOT) THEN
!             fields to interpolate anisotropy and direction
              NFPVT0=NFPVT0+1
              MASDO=NFPVT0
              NFPVT0=NFPVT0+1
              MADOU=NFPVT0
              NFPVT0=NFPVT0+1
              MADOV=NFPVT0
              EXIT
            ENDIF
          ENDDO
        ENDIF
        IF (NFP3H.GT.0.OR.NFP3S.GT.0.OR.NFP2DF.GT.0) THEN
!         Interpolated surf. temperature needed for APACHE
          NFPVT0=NFPVT0+1
          MATSI=NFPVT0
        ENDIF 
        IF (NFP3H.GT.0.OR.NFP3S.GT.0.OR.
     &      NFP2DF.GT.0.OR.NFPPHY.GT.0.OR.NFPXFU.GT.0) THEN
!         Output surface temperature
          NFPVT0=NFPVT0+1
          MATS0=NFPVT0
        ENDIF
        IF (NFPPHY.GT.0.OR.NFPXFU.GT.0) THEN
!         Surface moisture
          NFPVT0=NFPVT0+1
          MAHS0=NFPVT0
        ENDIF
      ENDIF


!*       3.  PRINT OUT FINAL VALUES
!            ----------------------

      WRITE(UNIT=NULOUT,FMT='(A)') ' '
      WRITE(NULOUT,'('' MODULE PTRFPB2 '')')
      WRITE(NULOUT,'('' NFPVT0 = '',I2
     &   ,'' MATS0 = '',I4,'' MAHS0 = '',I4,'' MATSI = '',I4
     &   ,'' MASDO = '',I4,'' MADOU = '',I4,'' MADOV = '',I4
     &   ,'' MAACT = '',I4,'' MAFIS = '',I4
     &   )') NFPVT0,MATS0,MAHS0,MATSI,MASDO,MADOU,MADOV,MAACT,MAFIS


      RETURN
      END SUBROUTINE SUFPTR2
