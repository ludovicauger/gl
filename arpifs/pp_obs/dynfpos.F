      SUBROUTINE DYNFPOS(CDCONF,LDCONF)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NSMAX    ,NPMAX    ,NFPAUXB  ,NFPSPA   ,
     &            NFPSPD   ,NFPDYNB
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LTRACEFP
      USE YOMFP4   , ONLY : NGT1FP   ,NAUXFPB  ,NSPAFP   ,NSPBFP   ,
     &            NSPDFP   ,NGT0FPB  ,NDYNFPB  ,NAVECFP  ,NBVECFP  ,
     &            NASCAFP  ,NBSCAFP  ,NLEIFP   ,NLEDFP   ,NAUX3FP  ,
     &            NGT03FP
      USE YOMFP4L  , ONLY : NFLDFPL  ,NBITFPL  ,NDOMFPL  ,NINDFPL  ,
     &            RLEVFPL  ,NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,RLEVAFPL ,
     &            RLEVDFPL ,RLEVFPXL ,NBITFPXL ,NDYNFPL  ,NAUXFPL  ,
     &            NAUX3FPL ,NGT0FPL  ,NGT03FPL ,NSPAFPL  ,NSPDFPL  ,
     &            NCSPAFPL ,NCSPDFPL
      USE PTRFP4   , ONLY : NFLDFPD  ,NBITFPD  ,NDOMFPD  ,NINDFPD  ,
     &            RLEVFPD  ,NFLDAFP  ,NFLDDFP  ,NFLDFPX  ,RLEVAFP  ,
     &            RLEVDFP  ,RLEVFPX  ,NBITFPX  ,NCSPAFP  ,NCSPDFP
      USE YOMFPF   , ONLY : LFPBE

#ifdef DOC

!**** *DYNFPOS*  - Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        Performs vertical then horizontal post-processing on dynamical fields

!**   INTERFACE.
!     ----------
!       *CALL* *DYNFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!             CDCONF : configuration of STEPO
!             LDCONF : configuration of DYNFPOS
!                      .TRUE. <=> all scans
!                      .FALSE.<=> one single scan on model levels

!        IMPLICIT ARGUMENTS
!        --------------------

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
!        M.Hamrud : 95-10-30 Changed CDCONF def.
!    R. El Khatib : 98-04-06  Tunable spectral packing
!        R. El Khatib 98-08-14 Simplify(?) scan controls
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CLVFP,CLHFP,CLLFP,CLWFP
      CHARACTER*9 CDCONF

!     CLVFP : Configuration for vertical post-processing
!     CLHFP : Configuration for horizontal post-processing
!     CLLFP : Configuration for lagged post-processing
!     CLWFP : Configuration for IOPACK


!*       1. FIND SCANS TO PERFORM
!           ---------------------

      IF (LDCONF) THEN
        IST=1
        IEN=5
      ELSE
        IST=0
        IEN=0
      ENDIF


!*       2. LOOP ON SCANS
!           -------------

      DO JSCAN=IST,IEN

!*     2.1 PREPARATIONS


!*     2.1.1 INITIALIZE CONFIGURATION

        CALL SUFPCONF(JSCAN,CLVFP,CLHFP,CLLFP,CLWFP,CFPFMT)

!*     2.1.2 INITIALIZE VERTICAL AND HORIZONTAL POST-PROCESSING

        IF (CLLFP.EQ.'0') THEN
!         Normal scan
          CALL SUVFPOS(CLVFP,NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,
     a     NGT0FPB,NDYNFPB,NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,
     &     NLEDFP,NAUX3FP,NGT03FP,NFLDFPD,RLEVFPD,NBITFPD,
     &     NDOMFPD,NINDFPD,NFLDAFP,NFLDDFP,RLEVAFP,RLEVDFP,
     &     NFLDFPX,RLEVFPX,NBITFPX,NCSPAFP,NCSPDFP)
        ELSE
!         Find first is lagged vertical pp is effective :
          CALL SUVFPOS(CLLFP,NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,
     a     NGT0FPB,NDYNFPB,NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,
     &     NLEDFP,NAUX3FP,NGT03FP,NFLDFPD,RLEVFPD,NBITFPD,
     &     NDOMFPD,NINDFPD,NFLDAFP,NFLDDFP,RLEVAFP,RLEVDFP,
     &     NFLDFPX,RLEVFPX,NBITFPX,NCSPAFP,NCSPDFP)         
          IF (NDYNFPB.GT.0) THEN
!           scan starts on model fields
            CALL SUVFPOS(CLVFP,NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,
     a       NGT0FPB,NDYNFPB,NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,
     &       NLEDFP,NAUX3FP,NGT03FP,NFLDFPD,RLEVFPD,NBITFPD,
     &       NDOMFPD,NINDFPD,NFLDAFP,NFLDDFP,RLEVAFP,RLEVDFP,
     &       NFLDFPX,RLEVFPX,NBITFPX,NCSPAFP,NCSPDFP)
          ELSE
!           No scan on this kind of level
            CYCLE
          ENDIF
        ENDIF

        IF (NDYNFPB.GT.0) THEN
         
!*       2.1.3 PRINT OUT DIMENSIONNING

          IF (LTRACEFP) THEN

            WRITE(UNIT=NULOUT,FMT='(
     &       '' DYNFPOS PRINTS OUT FOR CONFIGURATION '',3A1)')
     &       CLVFP,CLHFP,CLWFP
            WRITE(UNIT=NULOUT,FMT='('' NGT1FP = '',I4
     &       ,'' NAUXFPB = '',I4,'' NSPAFP = '',I4,'' NSPDFP = '',I4
     &       ,'' NSPBFP = '',I4,'' NGT0FPB = '',I4,'' NDYNFPB = '',I4)')
     &       NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,NGT0FPB,NDYNFPB
            WRITE(UNIT=NULOUT,FMT='('' NAVECFP = '',I4
     &       ,'' NBVECFP = '',I4,'' NASCAFP = '',I4
     &       ,'' NBSCAFP = '',I4,'' NLEIFP = '',I4,'' NLEDFP = '',I4)')
     &       NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,NLEDFP
            WRITE(UNIT=NULOUT,FMT='('' NAUX3FP = '',I4, '' NGT03FP = '',
     &       I4)') NAUX3FP,NGT03FP

          ENDIF

!*       2.2 POST-PROCESSING STEP


!        2.2.1 VERTICAL POST-PROCESSING

          CDCONF(2:2)='A'
          CDCONF(3:3)='A'
          CDCONF(4:4)='0'
          CDCONF(5:5)=CLVFP
          CDCONF(6:6)='0'
          IF (NSPAFP+NSPDFP.GT.0) THEN
            CDCONF(7:7)='P'
            CDCONF(8:8)='P'
            IF ((NSPDFP.GT.0)     .OR.
     &          (NPMAX.LT.NSMAX)  .OR.
     &          (LFPBE)) THEN
              CDCONF(9:9)='P'
            ELSE
              CDCONF(9:9)='0'
            ENDIF
          ELSE
            CDCONF(7:9)='000'
          ENDIF
          CALL STEPO(CDCONF)

!        2.2.2 HORIZONTAL POST-PROCESSING & LAGGED VERTICAL PP.

          IF (CLHFP.NE.'0') THEN
            CDCONF(1:1)='0'
            IF (NSPAFP+NSPDFP.GT.0) THEN
!              All output fields (fited or not) in grid points
              CDCONF(2:2)='P'
              CDCONF(3:3)='P'
            ELSE
!              No fited fields
              CDCONF(2:2)='0'
              CDCONF(3:3)='0'
            ENDIF
            CDCONF(4:4)='0'
            CDCONF(5:5)=CLHFP
            CDCONF(6:9)='0000'
            CALL STEPO(CDCONF)
            IF (CLLFP.NE.'0') THEN
              CALL SUVFPOS(CLLFP,NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,
     &         NGT0FPB,
     &         NDYNFPB,NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,
     &         NLEDFP,NAUX3FP,NGT03FP,NFLDFPD,RLEVFPD,NBITFPD,
     &         NDOMFPD,NINDFPD,NFLDAFP,NFLDDFP,RLEVAFP,RLEVDFP,
     &         NFLDFPX,RLEVFPX,NBITFPX,NCSPAFP,NCSPDFP)
              IF (LTRACEFP) THEN
                WRITE(UNIT=NULOUT,FMT='('' DYNFPOS PRINTS OUT FOR'',
     &           ''  CONFIGURATION '',3A1)') CLHFP,CLLFP,CLWFP
                WRITE(UNIT=NULOUT,FMT='('' NGT1FP = '',I4
     &           ,'' NAUXFPB = '',I4,'' NSPAFP = '',I4
     &           ,'' NSPDFP = '',I4,'' NSPBFP = '',I4
     &           ,'' NGT0FPB = '',I4,'' NDYNFPB = '',I4)')
     &           NGT1FP,NAUXFPB,NSPAFP,NSPDFP,NSPBFP,NGT0FPB,NDYNFPB
                WRITE(UNIT=NULOUT,FMT='('' NAVECFP = '',I4
     &           ,'' NBVECFP = '',I4,'' NASCAFP = '',I4
     &           ,'' NBSCAFP = '',I4,'' NLEIFP = '',I4
     &           ,'' NLEDFP = '',I4)')
     &           NAVECFP,NBVECFP,NASCAFP,NBSCAFP,NLEIFP,NLEDFP
                WRITE(UNIT=NULOUT,FMT='('' NAUX3FP = '',I4
     &           , '' NGT03FP = '',I4)') NAUX3FP,NGT03FP
              ENDIF
              CDCONF(1:4)='0000'
              CDCONF(5:5)=CLLFP
              CDCONF(6:9)='0000'
              CALL STEPO(CDCONF)
            ENDIF
          ENDIF

!        2.2.3 WRITE OUT POST-PROCESSED FIELDS

!        "Lagged" variables to write out post-processed fields
          CALL SUVFPOSL(NDYNFPL,NFLDFPL,NBITFPL,NDOMFPL,NINDFPL,
     &     RLEVFPL,NGT0FPL,NAUXFPL,NGT03FPL,NAUX3FPL,
     &     NSPAFPL,NSPDFPL,NFLDAFPL,NFLDDFPL,RLEVAFPL,
     &     RLEVDFPL,NFLDFPXL,RLEVFPXL,NBITFPXL,
     &     NFPDYNB,NFPDOM,NFPSPA,NFPSPD,NFPAUXB,
     &     NDYNFPB,NFLDFPD,NBITFPD,NDOMFPD,NINDFPD,
     &     RLEVFPD,NGT0FPB,NAUXFPB,NGT03FP,NAUX3FP,
     &     NSPAFP,NSPDFP,NFLDAFP,NFLDDFP,RLEVAFP,
     &     RLEVDFP,NFLDFPX,RLEVFPX,NBITFPX,NCSPAFP,NCSPDFP,
     &     NCSPAFPL,NCSPDFPL)

          CDCONF(1:1)=CLWFP

        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE DYNFPOS
