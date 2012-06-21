      SUBROUTINE JGNR(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PGEMU,KMAPMOCV,
     &     PVORT0,PDIVT0,PHGTT0,PQT0,PSPT0,
     &     PVORT1,PDIVT1,PHGTT1,PQT1,PSPT1)

!      JGNR - Jb Grid point computations

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration of work
!       KGL1, KGL2 - first and last latitude of computations
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset
!       PVORT0 - zonal wind at time t
!       PDIVT0 - meridional wind at time t
!       PHGT0 - temperature at time t
!       PQT0 - specific humidity at time t
!       PSPT0- surface pressure variable at time t
!     Output:
!       PVORT1 - zonal wind at time t + dt
!       PDIVT1 - meridional wind at time t + dt
!       PHGT1 - temperature at time t + dt
!       PQT1 - specific humidity at time t + dt
!       PSPT1- surface pressure variable at time t + dt

!     Author:  W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 90-03-09.
!     MODIFIED W HECKLEY 91-01-20
!     Bill Heckley/Mats Hamrud 911015:Use MIOLIB for IO on forecast error files
!     Bill Heckley 04:02:92 - Use of either P or T as mass variable
!     Bill Heckley 10:03:92 - Projection onto vertical eigenvectors
!     Bill Heckley 30:03:92 - IO scheme
!     E Andersson  09:03:94 - Avoid IO if LNONSEP, u,v,P
!     M. Fisher    20:09:95 - Univariate tropics
!     Mats Hamrud  95-12-15   Remove NFGM .ne. 1, cleaning
!     Mats Hamrud  96-03-15   Preparation for message passing 
!     F. Bouttier  96-04-17   Modification of vertical correlations
!     J. Derber    96-07-17   Implement LJGBAL option
!     F. Bouttier  96-07-17   Correct comments
!     M. Fisher    01:08:96 - Normalize vorticity and divergence with
!                             vorticity errors rather than wind errors.
!     E.Andersson  96-10-15   Re-introduce LCFCE (=const bg errors)
!     M.Fisher     96-12-05   LCFCE now done by setting ZFCE constant
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMCST   , ONLY : RPI
      USE YOMCT0   , ONLY : LMESSP
      USE YOMJG    , ONLY : LIOFCE   ,LNOQ     ,LJGTROP  ,LJGUTRP  ,
     &            LJGG     ,LJGR     ,LJGU     ,LMOCV    ,LSTABAL  ,
     &            FMOCVV   ,FMOCVD   ,FMOCVP   ,NIOFCE   ,NOFCEF   ,
     &            NPCKFFCE ,NEXPBFCE ,RLJGMV   ,RLJGUV   ,RJGMUR
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NLATPBF
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,
     &            NFCEBTU  ,NFCEBD   ,NFCEBSPU ,FCEBUF   ,NSTAFCEB

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

      REAL PVORT0(NPROMA,NFLEVG),     PDIVT0(NPROMA,NFLEVG)
      REAL PHGTT0(NPROMA,NFLEVG),     PQT0(NPROMA,NFLEVG)
      REAL PSPT0(NPROMA)

      REAL PVORT1(NPROMA,NFLEVG),     PDIVT1(NPROMA,NFLEVG)
      REAL PHGTT1(NPROMA,NFLEVG),     PQT1(NPROMA,NFLEVG)
      REAL PSPT1(NPROMA)

      REAL PGEMU(NPROMA)
      INTEGER KMAPMOCV(NPROMA)

      REAL ZTROPM(NPROMA),ZTROPVO(NPROMA),ZTROPD(NPROMA)
      REAL ZBX(NFLEVG),ZBY(NFLEVG)
      REAL,TARGET  :: ZFCE   (NPROMA,NOFCEF)
      REAL,POINTER :: ZFCEVO (:,:)
      REAL,POINTER :: ZFCEHGT(:,:)
      REAL,POINTER :: ZFCEQ  (:,:)
      REAL,POINTER :: ZFCETU (:,:)
      REAL,POINTER :: ZFCED  (:,:)
      REAL,POINTER :: ZFCESPU(:)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE
!     ------------------------------------------------------------------

      IF (LMESSP) THEN
        IST   = 1
        IEND  = KNUMB
        ISTC  = 1
        IENDC = KNUMB
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
        ISTC  = NCIST(KGL1)
        IENDC = NCIEND(KGL2)
      ENDIF
      IPCT = NLATPBF(KGL1)
      CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     & FCEBUF,NLENFCEB,NSTAFCEB(IPCT)+(KSTGLO-1)*NOFCEF,LIOFCE,
     & ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

      IF (LSTABAL) THEN
        ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
        ZFCED   => ZFCE(:,NFCEBD +1:NFCEBD +NFLEVG)
        ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
        ZFCETU  => ZFCE(:,NFCEBTU+1:NFCEBTU+NFLEVG)
        ZFCESPU => ZFCE(:,NFCEBSPU+1)
      ELSE
        ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
        ZFCEHGT => ZFCE(:,NFCEBZ +1:NFCEBZ +NFLEVG)
        ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
      ENDIF

!     *        CALCULATE FACTORS WITH WHICH TO MODIFY SIGMAS IN THE TROPICS

      ZTROPM(:)  = 1.0
      ZTROPVO(:) = 1.0
      ZTROPD(:)  = 1.0

      IF (LJGTROP .AND. .NOT.LSTABAL) THEN
        DO JROF=IST,IEND
          ZLAT=ABS( ASIN(PGEMU(JROF)) )
          ZLAT=MAX(ZLAT-5.*RPI/180.,0.)
          ZWIDTH=RPI/12.
          IF (ZLAT.LT.ZWIDTH ) THEN
            ZFI=ZLAT*(RPI/2.)/ZWIDTH
            ZTROP=0.995-0.99*COS(ZFI)
            ZTROP2=0.995-0.99*0.5*COS(ZFI)
          ELSE
            ZTROP=0.995
            ZTROP2=0.995
          ENDIF

          IF (LJGG) THEN
            ZTROPM(JROF)  = ZTROPM(JROF)*(1.0+2.0*(1.-ZTROP))
            ZTROPD(JROF)  = ZTROPD(JROF)*ZTROP2
          ELSEIF (LJGR) THEN
            ZTROPVO(JROF)  = ZTROPVO(JROF)*ZTROP2
          ENDIF
        ENDDO
      ENDIF

      IF (LJGUTRP .AND. .NOT.LSTABAL) THEN
        DO JROF=IST,IEND
          ZLAT=ABS( ASIN(PGEMU(JROF)) )
          ZLAT=MAX(ZLAT-RLJGUV*RPI/180.,0.)
          ZWIDTH=RPI*(RLJGMV-RLJGUV)/180.
          ZTMIN = RJGMUR/SQRT(RJGMUR*RJGMUR +1.)
          IF (ZLAT.LT.ZWIDTH ) THEN
            ZFI   = ZLAT*RPI/ZWIDTH
            ZTROP = ZTMIN + (1.-ZTMIN)*0.5*(1.-COS(ZFI))
          ELSE
            ZTROP=1.0
          ENDIF

          IF (LJGG) THEN
            ZTROPM(JROF)  = ZTROPM(JROF) *ZTROP
            ZTROPVO(JROF) = ZTROPVO(JROF)*ZTROP
            ZTROPD(JROF)  = ZTROPD(JROF) *ZTROP
          ELSEIF (LJGR) THEN
            ZTROPM(JROF)  = ZTROPM(JROF) *ZTROP
            ZTROPVO(JROF) = ZTROPVO(JROF)*ZTROP
            ZTROPD(JROF)  = ZTROPD(JROF) *ZTROP
          ELSEIF (LJGU) THEN
            ZTROPM(JROF)  = ZTROPM(JROF) *SQRT(1.0-ZTROP*ZTROP)
            ZTROPVO(JROF) = ZTROPVO(JROF)*SQRT(1.0-ZTROP*ZTROP)
            ZTROPD(JROF)  = ZTROPD(JROF) *SQRT(1.0-ZTROP*ZTROP)
          ENDIF
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!     *    1.   NORMALIZATION BY FORECAST ERRORS

      IF (CDCONF.EQ.'G' .OR. CDCONF.EQ.'W') THEN

!                   Vorticity

        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PVORT1(JROF,JLEV) = PVORT0(JROF,JLEV)*ZTROPVO(JROF)
     &                         /ZFCEVO(JROF,JLEV)
          ENDDO
        ENDDO

!                   Divergence

        IF (LSTABAL) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)/ZFCED(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)*ZTROPD(JROF)
     &                           /ZFCEVO(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                  Mass or Temperature

        IF (LSTABAL) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)/ZFCETU(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)*ZTROPM(JROF)
     &                           /ZFCEHGT(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                 Specific humidity

        IF (CDCONF.EQ.'G' .AND. .NOT.LNOQ) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PQT1(JROF,JLEV) = PQT0(JROF,JLEV)/ZFCEQ(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PQT1(JROF,JLEV) = PQT0(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                 Surface pressure

        IF (LSTABAL) THEN
          DO JROF=IST,IEND
            PSPT1(JROF) = PSPT0(JROF)/ZFCESPU(JROF)
          ENDDO
        ELSE
          DO JROF=IST,IEND
            PSPT1(JROF) = 0.
          ENDDO
        ENDIF


!          1.5 Modification of vertical correlations

        IF (LMOCV) THEN
          DO JROF=IST,IEND
            IF (KMAPMOCV(JROF)>0) THEN
!                                   Vorticity
              ZBX(:)=PVORT1(JROF,:)
              CALL MXVA(FMOCVV(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PVORT1(JROF,:)=ZBY(:)
!                                   Divergence
              ZBX(:)=PDIVT1(JROF,:)
              CALL MXVA(FMOCVD(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PDIVT1(JROF,:)=ZBY(:)
!                                   Mass
              ZBX(:)=PHGTT1(JROF,:)
              CALL MXVA(FMOCVP(1,1,1,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PHGTT1(JROF,:)=ZBY(:)
            ENDIF
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!     *    2.   MULTIPLICATION BY FORECAST ERRORS

      ELSEIF (CDCONF.EQ.'X') THEN

!                               Vorticity

        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PVORT1(JROF,JLEV) = PVORT0(JROF,JLEV)/ZTROPVO(JROF)
     &                         *ZFCEVO(JROF,JLEV)
          ENDDO
        ENDDO

!                                Divergence

        IF (LSTABAL) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)*ZFCED(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PDIVT1(JROF,JLEV) = PDIVT0(JROF,JLEV)/ZTROPD(JROF)
     &                           *ZFCEVO(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                                 Mass

        IF (LSTABAL) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)*ZFCETU(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PHGTT1(JROF,JLEV) = PHGTT0(JROF,JLEV)/ZTROPM(JROF)
     &                           *ZFCEHGT(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                               Specific humidity

        IF (.NOT.LNOQ) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PQT1(JROF,JLEV) = PQT0(JROF,JLEV)*ZFCEQ(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PQT1(JROF,JLEV) = PQT0(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

!                                  Surface pressure

        IF (LSTABAL) THEN
          DO JROF=IST,IEND
            PSPT1(JROF) = PSPT0(JROF)*ZFCESPU(JROF)
          ENDDO
        ELSE
          DO JROF=IST,IEND
            PSPT1(JROF) = 0.
          ENDDO
        ENDIF

!          2.5 Modification of vertical correlations

        IF (LMOCV) THEN
          DO JROF=IST,IEND
            IF (KMAPMOCV(JROF)>0) THEN
!                                   Vorticity
              ZBX(:)=PVORT1(JROF,:)
              CALL MXVA(FMOCVV(1,1,2,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PVORT1(JROF,:)=ZBY(:)
!                                   Divergence
              ZBX(:)=PDIVT1(JROF,:)
              CALL MXVA(FMOCVD(1,1,2,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PDIVT1(JROF,:)=ZBY(:)
!                                   Mass
              ZBX(:)=PHGTT1(JROF,:)
              CALL MXVA(FMOCVP(1,1,2,KMAPMOCV(JROF)),1,NFLEVG,ZBX,1,
     &                      ZBY,1,NFLEVG,NFLEVG)
              PHGTT1(JROF,:)=ZBY(:)
            ENDIF
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

      ELSE
        WRITE(*,'('' INVALID CDCONF, IN JGNR:'',A)') CDCONF
        CALL ABOR1('JGNR: ABOR1 CALLED')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JGNR
