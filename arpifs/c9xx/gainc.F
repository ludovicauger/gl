      SUBROUTINE GAINC(POROH,PTSH,PTDH,PSNIH,PWSH,PWDH,PSWH,PTCH,PWCH,
     &                 KOROG,PCORD,LDFIOR,LDANISO,PWSMAX1,PWDMAX1,
     &                 PWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2,KCLIMA,
     &                 PTS,PWS,PTP,PWP,PSNS,PGZ0F,PALBF,PEMISF,PGETRL,
     &                 PITM,PVEG,PVRLAN,PVRLDI,PVAROG,PWL,PTPC,PWPC)

!**** *GAINC*  - Acclimates temperature soil moisture and snow

!     Purpose.
!     --------
!           GAINC tests the orography coherence in model and climat
!       files. It also contains the possibility to read orography from
!       an outside file. If necessary, the fit of temperature and snow
!       cover is done. In the case of big incosistency GAINC calls
!       ABORT with corresponding message for user advising proper
!       action.

!**   Interface.
!     ----------
!        *CALL* *GAINC(POROH,PTSH,PTDH,PSNIH,PWSH,PWDH,PSWH,PTCH,PWCH
!    S                ,KOROG,PCORD,LDFIOR,LDANISO,PWSMAX1,PWDMAX1
!    S                ,PWCMAX1,PWSMAX2,PWDMAX2,PWCMAX2)

!        Explicit arguments :
!        --------------------
!        Characteristics of first geometry:

!        POROH      :     Orography horizontally interpolated
!        PTSH       :     Surface temperature        -"-
!        PTDH       :     Deep soil temperature      -"-
!        PSNIH      :     Snow cover                 -"-
!        PWSH       :     Soil moisture              -"-
!        PWDH       :     Deep soil moisture         -"-
!        PSWH       :     Skin water                 -"-
!        PTCH       :     "Clim" soil temperature    -"-
!        PWCH       :     "Clim" soil water          -"-
!        KOROG      :     Swich key for orography
!        PCORD      :     Critical orography difference between the
!                         *FA1* and *climatology 1*
!        LDFIOR     :     .TRUE. if outside orography file contains
!                         the poles and vice versa
!        LDANISO    :     .TRUE. if the user knows that he can (and
!                         wants) to get non dummy s.g.s. orography
!                         anisotropy and orientation
!        PWSMAX1    :     Maximum value of soil moisture 1
!        PWDMAX1    :     Maximum value of deep soil moisture 1
!        PWCMAX1    :     Maximum value of "clim" soil moisture 1
!        PWSMAX2    :     Maximum value of soil moisture 2
!        PWDMAX2    :     Maximum value of deep soil moisture 2
!        PWCMAX2    :     Maximum value of "clim" soil moisture 2

!        Implicit arguments :
!        --------------------

!        PARDIM
!        YOMLUN
!        YOMDIM
!        YOMDPHY
!        YOMCST
!        YOMSTA
!        YOMGEM
!        YOMGP0
!        YOMGPD
!        YOMGC
!        YOMRIP
!        YOMPHY
!        YOEPHY
!        FCTTRM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        FACILE
!        FAIENC
!        FAIRME
!        SPEREESM
!        REESPESM

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Modifications.
!     --------------
!        Original : 92-03-21
!        Modified : 92-11-26 M. Hortal  ECMWF (KCLIMA=2 option added)
!                   and some changes for LEPHYS=.T.
!        Modified : 95-06-06 L. Isaksen  Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NULCL2   ,NULUSR3
      USE YOMCST   , ONLY : RG       ,RV       ,RCPV     ,RETV     ,
     &            RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,
     &            RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,
     &            RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMCT0   , ONLY : LRPOLE   ,LMESSP
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMGC    , ONLY : OROG
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMPHY   , ONLY : LMPHYS
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMPHYDS , ONLY : CSOILB   ,CSNOWG   ,CRESVR   ,CVARSF   ,
     &            CVCLIP

      IMPLICIT LOGICAL(L)


      REAL POROH(NDGL*NDLON)
      REAL PTSH (NDGL*NDLON)
      REAL PTDH (NDGL*NDLON)
      REAL PSNIH(NDGL*NDLON)
      REAL PWSH (NDGL*NDLON)
      REAL PWDH (NDGL*NDLON)
      REAL PSWH (NDGL*NDLON)
      REAL PTCH (NDGL*NDLON)
      REAL PWCH (NDGL*NDLON)

      REAL PTS(0:NDLSM,NDGSA:NDGEN),     PWS(0:NDLSM,NDGSA:NDGEN)
      REAL PTP(0:NDLSM,NDGSA:NDGEN),     PWP(0:NDLSM,NDGSA:NDGEN)
      REAL PSNS(0:NDLSM,NDGSA:NDGEN),    PGZ0F(0:NDLSM,NDGSA:NDGEN)
      REAL PALBF(0:NDLSM,NDGSA:NDGEN),   PEMISF(0:NDLSM,NDGSA:NDGEN)
      REAL PGETRL(0:NDLSM,NDGSA:NDGEN),  PITM(0:NDLSM,NDGSA:NDGEN)
      REAL PVEG(0:NDLSM,NDGSA:NDGEN),    PVRLAN(0:NDLSM,NDGSA:NDGEN)
      REAL PVRLDI(0:NDLSM,NDGSA:NDGEN),  PVAROG(0:NDLSM,NDGSA:NDGEN,4)
      REAL PWL(0:NDLSM,NDGSA:NDGEN),     PTPC(0:NDLSM,NDGSA:NDGEN)
      REAL PWPC(0:NDLSM,NDGSA:NDGEN)

!*    Local arrays:

      REAL ZOROG2 (NDLON,NDGL),              ZORCL2(NDLON,NDGL)
      REAL ZDIFDIF(NDLON,NDGL)

      REAL ZTSCL2 (NDLON,NDGL),              ZTDCL2(NDLON,NDGL)
      REAL ZWSCL2 (NDLON,NDGL),              ZWDCL2(NDLON,NDGL)
      REAL ZSNCL2 (NDLON,NDGL),              ZSWCL2(NDLON,NDGL)
      REAL ZTCCL2 (NDLON,NDGL),              ZWCCL2(NDLON,NDGL)


      REAL ZREAL2(NDLON*(NDGL+2))

      REAL ZREEL(NBDYSZ)

      REAL ZSPEC(NSPEC2), ZSPECI(NSEFRE)
      CHARACTER*16 CLSTAT

!      -----------------------------------------------------------

#include "fcttrm.h"

!      -----------------------------------------------------------

      IF (LMESSP) CALL ABOR1('DACTYLO: NOT IMPLEMENTED FOR MESS. PAS.')


!*       1.    Preparations.
!              -------------


      ZEPSOR = 0.5*RG
      ZDTDZSG= -RDTDZ1/RG

      IF(LRPOLE.AND.NDGSA.LE.0) THEN
        IDEB2= 0
        IFIN2= NDGL+1
      ELSE
        IDEB2= 1
        IFIN2= NDGL
      ENDIF

 101  FORMAT(8D10.3/8D10.3)

      DO J  = 1,NBDYSZ
        ZREEL(J) = 0.
      ENDDO

!*       1.1   Read climatological file CLIMAT2

      CALL FACILE(IREP,NULCL2,'SURF',1,'GEOPOTENTIEL',ZREAL2,
     &            .FALSE.)

      INDEX=NLOEN(1)
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)
          ZORCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO


!      -----------------------------------------------------------


!*       2.    Make ready the output orography.
!              --------------------------------


      IF(KOROG.EQ.0) THEN

!*       2.1   Take climatological one.

        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZOROG2(JLON,JLAT) = ZORCL2(JLON,JLAT)
          ENDDO
        ENDDO

      ELSEIF(KOROG.EQ.1) THEN

!*       2.2   Take interpolated one.

        INDEX=0

        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZREEL(JLON+NSTAGP(JLAT)) = POROH(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

!***        Fit it spectrally

        CALL REESPESM(1,1,ZSPEC,ZREEL)

        CALL SPEREESM(1,1,ZSPEC,ZREEL,.FALSE.)

        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZOROG2(JLON,JLAT)  = ZREEL(JLON+NSTAGP(JLAT))
          ENDDO
        ENDDO


      ELSEIF(KOROG.EQ.2) THEN

!*       2.3   Read output orography from outside.

        CALL FACILE(IREP,NULUSR3,'SURF',1,'GEOPOTENTIEL',ZREAL2,
     &   .FALSE.)

        INDEX=0
        IF(LDFIOR) INDEX=NLOEN(1)

        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZREEL(JLON+NSTAGP(JLAT)) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

!***        Fit it spectrally

        CALL REESPESM(1,1,ZSPEC,ZREEL)

        CALL SPEREESM(1,1,ZSPEC,ZREEL,.FALSE.)

        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZOROG2(JLON,JLAT)  = ZREEL(JLON+NSTAGP(JLAT))
          ENDDO
        ENDDO

      ELSE

        WRITE(NULOUT,*) 'GAINC: WRONG KOROG !!! ***'
        WRITE(NULOUT,*) 'WHAT DEVIL JOB WITH OROGRAPHY DO YOU WANT? '
        CALL ABOR1('GAINC: ABOR1 CALLED')

      ENDIF


!      -----------------------------------------------------------


!*       3.    Test the consistency for each orography dataset.
!              ------------------------------------------------


      ZROSA1 = 0.
      ZROSA2 = 0.
      ZROSAT = 0.

      INDEX = 0
      DO JLAT = 1, NDGL
        DO JLON = 1, NLOEN(JLAT)
          ZDIFF1 = POROH(INDEX+JLON)-OROG(JLON+NSTAGP(JLAT))
          ZDIFF2 = ZOROG2(JLON,JLAT)-ZORCL2(JLON,JLAT)
          IF(KCLIMA.EQ.1) THEN
            ZDIFDIF(JLON,JLAT) = ZDIFF2 - ZDIFF1
            ZDABST = ABS(ZDIFF2 - ZDIFF1)
            IF(ABS(ZDIFF1).GT.ZROSA1) ZROSA1 = ABS(ZDIFF1)
            IF(ABS(ZDIFF2).GT.ZROSA2) ZROSA2 = ABS(ZDIFF2)
            IF(ZDABST.GT.ZROSAT) ZROSAT = ZDABST
          ELSE
            ZDIFDIF(JLON,JLAT) = POROH(INDEX+JLON)-ZORCL2(JLON,JLAT)
          ENDIF
        ENDDO
        INDEX = INDEX+NLOEN(JLAT)
      ENDDO

      IF(ZROSA1.GT.PCORD) THEN
        WRITE(NULOUT,*) '***GAINC:  DISCORDANCE *FA1* WITH *CLIMAT1* '
        WRITE(NULOUT,*) 'THERE IS TOO BIG DIFFERENCE IN OROGRAPHY '
        WRITE(NULOUT,'(A17,D12.4)') 'CRITICAL VALUE : ',PCORD
        WRITE(NULOUT,'(A17,D12.4)') 'REAL DIFFERENCE: ',ZROSA1
        WRITE(NULOUT,*) 'PLEASE, RERUN 923 WITH *FA1* OROGRAPHY READ.'
        CALL ABOR1('GAINC: ABOR1 CALLED')
      ELSEIF(ZROSA2.GT.PCORD) THEN
        WRITE(NULOUT,*) '***GAINC:  DISCORDANCE *FA2* WITH *CLIMAT2* '
        WRITE(NULOUT,*) 'THERE IS TOO BIG DIFFERENCE IN OROGRAPHY '
        WRITE(NULOUT,'(A17,D12.4)') 'CRITICAL VALUE : ',PCORD
        WRITE(NULOUT,'(A17,D12.4)') 'REAL DIFFERENCE: ',ZROSA2
        IF(KOROG.EQ.1) THEN
          WRITE(NULOUT,*) 'INTERPOLATED OROGRAPHY IS WRITTEN TO *FA2*'
          WRITE(NULOUT,*) 'WRITING IS DONE FOR SPECTRAL COEFFICIENTS '
          DO JLAT = 1, NDGL
            DO JLON = 1, NLOEN(JLAT)
              ZREEL(JLON+NSTAGP(JLAT)) = ZOROG2(JLON,JLAT)
            ENDDO
          ENDDO

          CALL REESPESM(1,1,ZSPEC,ZREEL)
          DO JSP=1,NSEFRE
            ZSPECI(JSP)=ZSPEC(NSPINDX(JSP))
          ENDDO

          CALL FAIENC(IREP,NINISH,'SPECSURF',1,'GEOPOTENTIEL',ZSPECI,
     &     .TRUE.)
          WRITE(NULOUT,*) 'THE *FA2* IS JUST NOW CLOSED *** '
          WRITE(NULOUT,*) 'PLEASE, RERUN 923, WITH *FA2* OROG. READ.'

          CLSTAT='UNKNOWN'
          CALL FAIRME(IREP,NINISH,CLSTAT)
          CALL ABOR1('GAINC: ABOR1 CALLED')

        ELSEIF(KOROG.EQ.2) THEN
          WRITE(NULOUT,*) 'PLEASE, RERUN 923, WITH YOUR OROG. READ.'
          CALL ABOR1('GAINC: ABOR1 CALLED')
        ENDIF

      ELSEIF(ZROSAT.GT.PCORD) THEN
        WRITE(NULOUT,*) '***GAINC:  WARNING FOR TOTAL COMPARISON '
        WRITE(NULOUT,*) 'THERE IS TOO BIG ASYMMETRY   IN OROGRAPHY '
        WRITE(NULOUT,'(A17,D12.4)') 'CRITICAL VALUE : ',PCORD
        WRITE(NULOUT,'(A18,D12.4)') 'TOTAL DIFFERENCE: ',ZROSAT
        WRITE(NULOUT,'(A22,D12.4)') 'MAX. DIFF. FA1 - CL1: ',ZROSA1
        WRITE(NULOUT,'(A22,D12.4)') 'MAX. DIFF. FA2 - CL2: ',ZROSA2

      ENDIF

      IF(ZROSA1.GT.ZEPSOR) THEN

        WRITE(NULOUT,*) '*GAINC: WARNING ** FA1 *** CLIMAT 1 ***'
        WRITE(NULOUT,*) '*NOT THE SAME OROGRAPHY : '
        WRITE(NULOUT,'(A17,D12.4)') 'MAX. DIFFERENCE: ',ZROSA1

      ELSEIF(ZROSA2.GT.ZEPSOR) THEN

        WRITE(NULOUT,*) '*GAINC: WARNING ** FA2 *** CLIMAT 2 ***'
        WRITE(NULOUT,*) '*NOT THE SAME OROGRAPHY : '
        WRITE(NULOUT,'(A17,D12.4)') 'MAX. DIFFERENCE: ',ZROSA2

      ENDIF

      DO JLAT = 1, NDGL
        DO JLON = 1, NLOEN(JLAT)
          OROG(JLON+NSTAGP(JLAT)) = ZOROG2(JLON,JLAT)
        ENDDO
      ENDDO


!      --------------------------------------------------------------


!*       4.    Read the output climatology and correct the variables.
!              ------------------------------------------------------


!*       4.1   Read climatological file CLIMAT2

      IF(KCLIMA.NE.2) THEN
        CALL FACILE(IREP,NULCL2,CRESVR(1)(1:4),1,CRESVR(1)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZTSCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,CSOILB(1,1)(1:4),1,CSOILB(1,1)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZTDCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,CSNOWG(1)(1:4),1,CSNOWG(1)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZSNCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,'SURF',1,'PROP.RMAX.EAU',ZREAL2,
     &   .FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZWSCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,'PROF',1,'PROP.RMAX.EAU',ZREAL2,
     &   .FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZWDCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO
      ENDIF

      IF (LEPHYS) THEN

!        CALL FACILE(IREP,NULCL2,CSOILB(2,2)(1:4),1,CSOILB(2,2)(5:),
!    S               ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
!        ZSWCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
            ZSWCL2(JLON,JLAT) = 0.
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,CVCLIP(1)(1:4),1,CVCLIP(1)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZTCCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

        CALL FACILE(IREP,NULCL2,CVCLIP(2)(1:4),1,CVCLIP(2)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        DO JLAT=1,NDGL
          DO JLON=1,NLOEN(JLAT)
            ZWCCL2(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

      ENDIF

!*       4.2   Correct surface variables


      INDEX=0
      DO JLAT=1,NDGL
        DO JLON=1,NLOEN(JLAT)

          ZLSM = PITM(JLON,JLAT)

          IF(KCLIMA.EQ.1) THEN
            PTS(JLON,JLAT) = PTSH(INDEX+JLON) + ZTSCL2(JLON,JLAT) -
     &       PTS(JLON,JLAT) - ZDTDZSG*ZDIFDIF(JLON,JLAT)

            PTP(JLON,JLAT) = (PTDH(INDEX+JLON)+ZTDCL2(JLON,JLAT) -
     &       PTP(JLON,JLAT)-ZDTDZSG*ZDIFDIF(JLON,JLAT))*
     &       ZLSM + (1. - ZLSM)*PTS(JLON,JLAT)

            PWS(JLON,JLAT) = MAX(0.,MIN(1.,PWSH(INDEX+JLON) +
     &       ZWSCL2(JLON,JLAT) - PWS(JLON,JLAT)))*PWSMAX2*ZLSM +
     &       (1. - ZLSM)*PWSMAX2

            PWP(JLON,JLAT) = MAX(0.,MIN(1.,PWDH(INDEX+JLON) +
     &       ZWDCL2(JLON,JLAT) - PWP(JLON,JLAT)))*PWDMAX2*ZLSM +
     &       (1. - ZLSM)*PWDMAX2

            PSNS(JLON,JLAT) = MAX(0.,PSNIH(INDEX+JLON)+
     &       ZSNCL2(JLON,JLAT) - PSNS(JLON,JLAT))*ZLSM*
     &       MAX(0.,SIGN(1.,RTT-PTS(JLON,JLAT)))
          ELSE
            PTS(JLON,JLAT) = (PTSH(INDEX+JLON) + ZTCCL2(JLON,JLAT) -
     &       PTCH(INDEX+JLON))*ZLSM +(1.-ZLSM)*
     &       (PTSH(INDEX+JLON)-ZDTDZSG*ZDIFDIF(JLON,JLAT))

            PTP(JLON,JLAT) = (PTDH(INDEX+JLON)+ZTCCL2(JLON,JLAT) -
     &       PTCH(INDEX+JLON))*ZLSM + (1.-ZLSM)*
     &       (PTDH(INDEX+JLON)-ZDTDZSG*ZDIFDIF(JLON,JLAT))

            PWS(JLON,JLAT) = MAX(0.,MIN(1.,PWSH(INDEX+JLON) +
     &       ZWCCL2(JLON,JLAT) - PWCH(INDEX+JLON)))*PWSMAX2*ZLSM +
     &       (1. - ZLSM)*PWSMAX2

            PWP(JLON,JLAT) = MAX(0.,MIN(1.,PWDH(INDEX+JLON) +
     &       ZWCCL2(JLON,JLAT) - PWCH(INDEX+JLON)))*PWDMAX2*ZLSM +
     &       (1. - ZLSM)*PWDMAX2

          ENDIF

          IF (LEPHYS) THEN

            PWL(JLON,JLAT) = MAX(0.,PSWH(INDEX+JLON)+
     &       ZSWCL2(JLON,JLAT) - PWL(JLON,JLAT))*ZLSM

            PTPC(JLON,JLAT) = PTCH(INDEX+JLON)*ZLSM +
     &       (1. - ZLSM)*(PTCH(INDEX+JLON)-
     &       ZDTDZSG*ZDIFDIF(JLON,JLAT))

            PWPC(JLON,JLAT) = MAX(0.,MIN(1.,PWCH(INDEX+JLON)))*
     &       PWCMAX2*ZLSM + (1. - ZLSM)*PWCMAX2

          ENDIF

        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO

!      --------------------------------------------------------------


!*       5.    Copy the others surface fields from climat file.
!              ------------------------------------------------


!*       5.1   Albedo

      CALL FACILE(IREP,NULCL2,CVARSF(2)(1:4),1,CVARSF(2)(5:),
     &            ZREAL2,.FALSE.)

      INDEX=NLOEN(1)
      IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
      DO JLAT=IDEB2,IFIN2
        DO JLON=1,NLOEN(JLAT)
          PALBF(JLON,JLAT) = ZREAL2(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO

!*       5.2   Emissivity

      IF(LEPHYS) THEN
        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PEMISF(JLON,JLAT) = 0.995
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO
      ELSE
        CALL FACILE(IREP,NULCL2,CVARSF(3)(1:4),1,CVARSF(3)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PEMISF(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO
      ENDIF

!*       5.3   Standard deviation

      CALL FACILE(IREP,NULCL2,CVARSF(4)(1:4),1,CVARSF(4)(5:),
     &            ZREAL2,.FALSE.)

      INDEX=NLOEN(1)
      IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
      DO JLAT=IDEB2,IFIN2
        DO JLON=1,NLOEN(JLAT)
          PGETRL(JLON,JLAT) = ZREAL2(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO

!*       5.4   Vegetation

      CALL FACILE(IREP,NULCL2,CVARSF(6)(1:4),1,CVARSF(6)(5:),
     &            ZREAL2,.FALSE.)

      INDEX=NLOEN(1)
      IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
      DO JLAT=IDEB2,IFIN2
        DO JLON=1,NLOEN(JLAT)
          PVEG(JLON,JLAT) = ZREAL2(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO

!*       5.5   Roughness length

      CALL FACILE(IREP,NULCL2,CVARSF(1)(1:4),1,CVARSF(1)(5:),
     &            ZREAL2,.FALSE.)

      INDEX=NLOEN(1)
      IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
      DO JLAT=IDEB2,IFIN2
        DO JLON=1,NLOEN(JLAT)
          PGZ0F(JLON,JLAT) = ZREAL2(INDEX+JLON)
        ENDDO
        INDEX=INDEX+NLOEN(JLAT)
      ENDDO

!*          5.6   Anisotropy of s.g.s. orography


      IF(LDANISO) THEN

        IF(LMPHYS) CVARSF(7)='SURFVAR.GEOP.ANI'
        CALL FACILE(IREP,NULCL2,CVARSF(7)(1:4),1,CVARSF(7)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVRLAN(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO
      ELSE
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVRLAN(JLON,JLAT)=1.
          ENDDO
        ENDDO
      ENDIF

!*          5.7   Orientation of s.g.s. orography


      IF(LDANISO) THEN

        IF(LMPHYS) CVARSF(8)='SURFVAR.GEOP.DIR'
        CALL FACILE(IREP,NULCL2,CVARSF(8)(1:4),1,CVARSF(8)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVRLDI(JLON,JLAT) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO
      ELSE
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVRLDI(JLON,JLAT)=0.
          ENDDO
        ENDDO
      ENDIF

      IF (LEPHYS) THEN

!*          6.1   East-West Standard deviation

        CALL FACILE(IREP,NULCL2,CVARSF(9)(1:4),1,CVARSF(9)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVAROG(JLON,JLAT,1) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

!*          6.2   North-South Standard deviation

        CALL FACILE(IREP,NULCL2,CVARSF(7)(1:4),1,CVARSF(7)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVAROG(JLON,JLAT,2) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

!*          6.3   North/West-South/East Standard deviation

        CALL FACILE(IREP,NULCL2,CVARSF(8)(1:4),1,CVARSF(8)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVAROG(JLON,JLAT,3) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

!*          6.4   North/East-South/West Standard deviation

        CALL FACILE(IREP,NULCL2,CVARSF(10)(1:4),1,CVARSF(10)(5:),
     &   ZREAL2,.FALSE.)

        INDEX=NLOEN(1)
        IF(LRPOLE.AND.NDGSA.LE.0) INDEX=0
        DO JLAT=IDEB2,IFIN2
          DO JLON=1,NLOEN(JLAT)
            PVAROG(JLON,JLAT,4) = ZREAL2(INDEX+JLON)
          ENDDO
          INDEX=INDEX+NLOEN(JLAT)
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE GAINC
