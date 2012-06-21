      SUBROUTINE SU4FPOS(LDPLPP,LDPLPP9,LDAGHIS,KTIME)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS  ,NVECPDS  ,NVECCDS  ,NVECXDS  ,NITMPDS  ,
     &            NITMCDS  ,NITMXDS  ,NBITPDS  ,NBITCDS  ,NBITXDS
      USE YOMFPC   , ONLY : CFPDOM   ,RFP3P    ,RFP3H    ,RFP3TH   ,
     &            RFP3PV   ,NRFP3S   ,NFPDOM   ,NFPPHY   ,NFPCFU   ,
     &            NFPXFU   ,LTRACEFP ,LFPCNT
      USE YOM4FPOS , ONLY : NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,
     &            NOFPTH   ,NCPFP    ,NCHFP    ,NCTFP    ,NCVFP    ,
     &            NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,
     &            NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,
     &            NISFP    ,NPFP     ,NHFP     ,NTFP     ,NVFP     ,
     &            NSFP     ,NOFP2A   ,NC2FP    ,NI2FP    ,NAPHYFP9 ,
     &            NAXFUFP9 ,NCPHYFP9 ,NCXFUFP9 ,NIPHYFP9 ,NIXFUFP9 ,
     &            NPHYFPB9 ,NXFUFPB9 ,NOFP2F   ,NTFPP    ,NTFPH    ,
     &            NTFPTH   ,NTFPPV   ,NTFPS
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE PTRFP4   , ONLY : NITMFPP  ,NBITFPP  ,NFLDFPP  ,NDOMFPP  ,
     &            NINDFPP  ,FPARITP

#ifdef DOC

!**** *SU4FPOS*  - INITIALIZE FULL-POS level 4

!     PURPOSE.
!     --------
!        INITIALIZE COMMON BLOCKS YOMFP4 AND PTRFP4, WHICH CONTAIN THE REQUESTS
!           FOR POST-PROCESSING AT A GIVEN TIME STEP.
!        THE GRID POINT FIELDS ARE STORED IN THE FOLLOWING ORDER :
!         PHY then CFU then XFU

!**   INTERFACE.
!     ----------
!       *CALL* *SU4FPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        LDPLPP : post-processing at time 0 (t)
!        LDPLPP9: post-processing at time 9 (t-delta t)
!        LDAGHIS: lagged post-processing for physics
!        KTIME  : time in model

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER ICPHYFP(NFPPHY), IAPHYFP(NFPPHY), IIPHYFP(NFPDOM,NFPPHY)
      INTEGER ICCFUFP(NFPCFU), IACFUFP(NFPCFU), IICFUFP(NFPDOM,NFPCFU)
      INTEGER ICXFUFP(NFPXFU), IAXFUFP(NFPXFU), IIXFUFP(NFPDOM,NFPXFU)

!     ICxxxFP : field pointer
!     IAxxxFP : number of subdomains for each field
!     IIxxxFP : indexes of the subdomains for each field

      CHARACTER CL*16
      CHARACTER*120 CLYFILE

!*       1. INITIALIZE REQUESTS ON PHYSICS AND FLUXES
!           -----------------------------------------

      IF (LDPLPP) THEN
        LLNOPPFIL=.TRUE.
        IF (LFPCNT) THEN
          CALL PPREQ(KTIME,LLNOPPFIL,CLYFILE)
        ENDIF
      ENDIF

      IF (LDAGHIS) THEN

!*       1.1 LAGGED REQUEST ON PHYSICS AND FLUXES
        IF (LDPLPP9) THEN                   !  PHY and XFU values are lagged :
          NPHYFPB=NPHYFPB9
          DO JFLD=1,NFPPHY
            ICPHYFP(JFLD)=NCPHYFP9(JFLD)
            IAPHYFP(JFLD)=NAPHYFP9(JFLD)
          ENDDO
          DO JFLD=1,NFPPHY
            DO JDOM=1,NFPDOM
              IIPHYFP(JDOM,JFLD)=NIPHYFP9(JDOM,JFLD)
            ENDDO
          ENDDO
          NXFUFPB=NXFUFPB9
          DO JFLD=1,NFPXFU
            ICXFUFP(JFLD)=NCXFUFP9(JFLD)
            IAXFUFP(JFLD)=NAXFUFP9(JFLD)
          ENDDO
          DO JFLD=1,NFPXFU
            DO JDOM=1,NFPDOM
              IIXFUFP(JDOM,JFLD)=NIXFUFP9(JDOM,JFLD)
            ENDDO
          ENDDO
        ENDIF
        IF (LDPLPP) THEN
          CALL SUFPPHY(NPHYFPB9,NCPHYFP9,NAPHYFP9,NIPHYFP9,
     &     NCFUFPB, ICCFUFP, IACFUFP, IICFUFP,
     &     NXFUFPB9,NCXFUFP9,NAXFUFP9,NIXFUFP9,
     &     LLNOPPFIL,CLYFILE)
        ENDIF

      ELSE

!*       1.2 NON-LAGGED REQUEST ON PHYSICS AND FLUXES
        IF (LDPLPP) THEN
          CALL SUFPPHY(NPHYFPB,ICPHYFP,IAPHYFP,IIPHYFP,
     &     NCFUFPB,ICCFUFP,IACFUFP,IICFUFP,
     &     NXFUFPB,ICXFUFP,IAXFUFP,IIXFUFP,
     &     LLNOPPFIL,CLYFILE)
        ENDIF

      ENDIF

!*       1.3 UPDATE DESCRIPTORS ARRAYS
      LLCFU=LDPLPP.AND.(NCFUFPB).GT.0
      LLPHY=((NPHYFPB+NXFUFPB).GT.0).AND.
     &      ((LDAGHIS.AND.LDPLPP9).OR.(.NOT.LDAGHIS.AND.LDPLPP))
      IFLD=0
      IF (LLPHY) THEN
        DO JFLD=1,NPHYFPB
          IFLD=IFLD+1
          NFLDFPP(IFLD)=ICPHYFP(JFLD)
          FPARITP(IFLD)=1.-2.*ABS(REAL(NVECPDS(ICPHYFP(JFLD))))
          NITMFPP(IFLD)=NITMPDS(ICPHYFP(JFLD))
          NBITFPP(IFLD)=NBITPDS(ICPHYFP(JFLD))
          NDOMFPP(IFLD)=IAPHYFP(JFLD)
          DO JSD=1,IAPHYFP(JFLD)
            NINDFPP(JSD,IFLD)=IIPHYFP(JSD,JFLD)
          ENDDO
        ENDDO
      ENDIF
      IF (LLCFU) THEN
        DO JFLD=1,NCFUFPB
          IFLD=IFLD+1
          NFLDFPP(IFLD)=ICCFUFP(JFLD)
          FPARITP(IFLD)=1.-2.*ABS(REAL(NVECCDS(ICCFUFP(JFLD))))
          NITMFPP(IFLD)=NITMCDS(ICCFUFP(JFLD))
          NBITFPP(IFLD)=NBITCDS(ICCFUFP(JFLD))
          NDOMFPP(IFLD)=IACFUFP(JFLD)
          DO JSD=1,IACFUFP(JFLD)
            NINDFPP(JSD,IFLD)=IICFUFP(JSD,JFLD)
          ENDDO
        ENDDO
      ENDIF
      IF (LLPHY) THEN
        DO JFLD=1,NXFUFPB
          IFLD=IFLD+1
          NFLDFPP(IFLD)=ICXFUFP(JFLD)
          FPARITP(IFLD)=1.-2.*ABS(REAL(NVECXDS(ICXFUFP(JFLD))))
          NITMFPP(IFLD)=NITMXDS(ICXFUFP(JFLD))
          NBITFPP(IFLD)=NBITXDS(ICXFUFP(JFLD))
          NDOMFPP(IFLD)=IAXFUFP(JFLD)
          DO JSD=1,IAXFUFP(JFLD)
            NINDFPP(JSD,IFLD)=IIXFUFP(JSD,JFLD)
          ENDDO
        ENDDO
      ENDIF

!*       2. INITIALIZE REQUESTS ON DYNAMICS
!           -------------------------------

      IF (LDPLPP) THEN
        CALL SUFPDYN(NTFPP,NTFPH,NTFPTH,NTFPPV,NTFPS,NOFP2F,
     &   NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPS,
     &   NAFPP,NAFPH,NAFPT,NAFPV,NAFPS,NOFP2A,
     &   NCPFP,NCHFP,NCTFP,NCVFP,NCSFP,NC2FP,
     &   NPFP,NHFP,NTFP,NVFP,NSFP,
     &   NIPFP,NIHFP,NITFP,NIVFP,NISFP,NI2FP,
     &   LLNOPPFIL,CLYFILE)
      ENDIF

!*       3. PRINT OUT REQUESTS
!           ------------------

      IF (LTRACEFP) THEN

        LLDYN=LDPLPP.AND.(NTFPP+NTFPH+NTFPTH+NTFPPV+NTFPS+NOFP2F.GT.0)

        IF (LLDYN.OR.LLCFU.OR.LLPHY) THEN
          WRITE(NULOUT,FMT='('' THE FOLLOWING FIELDS WILL BE '',
     &     ''POST_PROCESSED AT THE CURRENT TIME STEP :'')')
        ENDIF

        IF (LLDYN) THEN

!        Post-processing on P levels :
          DO JFLD=1,NTFPP
            DO JLEV=1,NOFPP(JFLD)
              IF (RFP3P(NPFP(JLEV,JFLD)).LT.100000.) THEN
                ILEV=NINT(RFP3P(NPFP(JLEV,JFLD))/100.)
              ELSE
                ILEV=NINT(RFP3P(NPFP(JLEV,JFLD))-100000.)
              ENDIF
              WRITE(NULOUT,FMT='(''P'',I3.3,A12,''/'',10(1X,A7))')
     &         ILEV,CNAM3DS(NCPFP(JFLD)),
     &         (CFPDOM(NIPFP(JD,JLEV,JFLD)),JD=1,NAFPP(JLEV,JFLD))
            ENDDO
          ENDDO

!        Post-processing on H levels :
          CL(1:1)='H'
          DO JFLD=1,NTFPH
            CL(5:)=CNAM3DS(NCHFP(JFLD))
            DO JLEV=1,NOFPH(JFLD)
              WRITE(UNIT=CL(2:4),FMT='(I3.3)') NINT(RFP3H(NHFP(JLEV,
     &         JFLD)))
              WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &         CL,(CFPDOM(NIHFP(JD,JLEV,JFLD)),JD=1,NAFPH(JLEV,JFLD))
            ENDDO
          ENDDO

          CL(1:1)='T'
          DO JFLD=1,NTFPTH
            CL(5:)=CNAM3DS(NCTFP(JFLD))
            DO JLEV=1,NOFPTH(JFLD)
              WRITE(UNIT=CL(2:4),FMT='(I3.3)') NINT(RFP3TH(NTFP(JLEV,
     &         JFLD)))
              WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &         CL,(CFPDOM(NITFP(JD,JLEV,JFLD)),JD=1,NAFPT(JLEV,JFLD))
            ENDDO
          ENDDO

!        Post-processing on PV levels :
          CL(1:1)='V'
          DO JFLD=1,NTFPPV
            CL(8:)=CNAM3DS(NCVFP(JFLD))
            DO JLEV=1,NOFPPV(JFLD)
              WRITE(UNIT=CL(2:7),FMT='(E6.0)') RFP3PV(NVFP(JLEV,JFLD))
              WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &         CL,(CFPDOM(NIVFP(JD,JLEV,JFLD)),JD=1,NAFPV(JLEV,JFLD))
            ENDDO
          ENDDO

!        Post-processing on S levels :
          DO JFLD=1,NTFPS
            DO JLEV=1,NOFPS(JFLD)
              WRITE(NULOUT,FMT='(''S'',I3.3,A12,''/'',10(1X,A7))')
     &         NRFP3S(NSFP(JLEV,JFLD)),CNAM3DS(NCSFP(JFLD)),
     &         (CFPDOM(NISFP(JD,JLEV,JFLD)),JD=1,NAFPS(JLEV,JFLD))
            ENDDO
          ENDDO

!        Post-processing on 2D fields :
          DO JFLD=1,NOFP2F
            WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &       CNAM2DS(NC2FP(JFLD)),(CFPDOM(NI2FP(JD,JFLD)),
     &       JD=1,NOFP2A(JFLD))
          ENDDO

        ENDIF


        IF (LLPHY) THEN
!        Post-processing on physics :
          DO JFLD=1,NPHYFPB
            WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &       CNAMPDS(ICPHYFP(JFLD)),(CFPDOM(IIPHYFP(JD,JFLD)),
     &       JD=1,IAPHYFP(JFLD))
          ENDDO

!        Post-processing on instantaneous fluxes :
          DO JFLD=1,NXFUFPB
            WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &       CNAMXDS(ICXFUFP(JFLD)),(CFPDOM(IIXFUFP(JD,JFLD)),
     &       JD=1,IAXFUFP(JFLD))
          ENDDO
        ENDIF


        IF (LLCFU) THEN
!        Post-processing on cumulated fluxes :
          DO JFLD=1,NCFUFPB
            WRITE(NULOUT,FMT='(A16,''/'',10(1X,A7))')
     &       CNAMCDS(ICCFUFP(JFLD)),(CFPDOM(IICFUFP(JD,JFLD)),
     &       JD=1,IACFUFP(JFLD))
          ENDDO
        ENDIF

      ENDIF

      IF (IFLD.GT.0) THEN
        WRITE(NULOUT,FMT='(''GLOBAL ARRAY DESCRIPORS :'')')
        IF (LLPHY) THEN
          DO JFLD=1,NPHYFPB
            WRITE(NULOUT,FMT='(A16,'' PARITY = '',F3.0,'' ITM = '',I1,
     &         '' NUMBER OF BITS = '',I3)')CNAMPDS(NFLDFPP(JFLD)),
     &         FPARITP(JFLD),NITMFPP(JFLD),NBITFPP(JFLD)
          ENDDO
        ENDIF
        IF (LLCFU) THEN
          DO JFLD=NPHYFPB+1,NPHYFPB+NCFUFPB
            WRITE(NULOUT,FMT='(A16,'' PARITY = '',F3.0,'' ITM = '',I1,
     &         '' NUMBER OF BITS = '',I3)')CNAMCDS(NFLDFPP(JFLD)),
     &         FPARITP(JFLD),NITMFPP(JFLD),NBITFPP(JFLD)
          ENDDO
        ENDIF
        IF (LLPHY) THEN
          DO JFLD=NPHYFPB+NCFUFPB+1,NPHYFPB+NCFUFPB+NXFUFPB
            WRITE(NULOUT,FMT='(A16,'' PARITY = '',F3.0,'' ITM = '',I1,
     &         '' NUMBER OF BITS = '',I3)')CNAMXDS(NFLDFPP(JFLD)),
     &         FPARITP(JFLD),NITMFPP(JFLD),NBITFPP(JFLD)
          ENDDO
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE SU4FPOS
