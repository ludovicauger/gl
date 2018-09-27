      SUBROUTINE ETAETA_NEW(KDIM1,NLON,NLAT,NSCA,                       &
     &                  ARAKAWA,REFPRE,LPSMOD,                          &
     &                  NLEVEC,AFEC,BFEC,FISEC,PSEC,TEC,UEC,VEC,QEC,    &
     &                  SCAEC,                                          &
     &                  NLEV,  AF,  BF,  FIS,  PS,  T,  U,  V,  Q,      &
     &                  SCA,                                            &
     &                  PSPREL,FI500,LPRINT,IPRINT,JPRINT,LUNPRN,       &
     &                  INTPM)
!
      USE glkind,           ONLY : jpim,jprb
      USE konstants,        ONLY : gravit,rair,cpair,epsilo
      USE integration,      ONLY : clear_vintgr,prep_vintgr,vintgr

      IMPLICIT NONE
!
      INTEGER(KIND=jpim) KDIM1,NLON,NLAT,NSCA
      CHARACTER*1 ARAKAWA
      REAL(KIND=jprb) REFPRE
      LOGICAL LPSMOD
      INTEGER(KIND=jpim) NLEVEC
      REAL(KIND=jprb)    AFEC(NLEVEC),BFEC(NLEVEC),                     &
     &         FISEC(KDIM1),                                            &
     &          PSEC(KDIM1),                                            &
     &           TEC(KDIM1,NLEVEC),                                     &
     &           UEC(KDIM1,NLEVEC),                                     &
     &           VEC(KDIM1,NLEVEC),                                     &
     &           QEC(KDIM1,NLEVEC),                                     &
     &          SCAEC(KDIM1,NLEVEC,NSCA)
      INTEGER(KIND=jpim) NLEV,                                          &
     &        INTPM(NSCA)
      REAL(KIND=jprb)    AF(NLEV),BF(NLEV),                             &
     &         FIS(KDIM1),                                              &
     &          PS(KDIM1),                                              &
     &           T(KDIM1,NLEV),                                         &
     &           U(KDIM1,NLEV),                                         &
     &           V(KDIM1,NLEV),                                         &
     &           Q(KDIM1,NLEV),                                         &
     &         SCA(KDIM1,NLEV,NSCA),                                    &
     &      PSPREL(KDIM1),                                              &
     &       FI500(KDIM1)
      LOGICAL LPRINT
      INTEGER(KIND=jpim) IPRINT,JPRINT,LUNPRN
!
!-----------------------------------------------------------------------
!
!*  WORK SPACE

!
      INTEGER(KIND=jpim) JPHOR,JSCA,JBLK,NBLKS,NEND
      PARAMETER (JPHOR=1000)
!
!     If you don't like the use of automatic arrays instead of
!     allocatables you can define the symbol below in your config file
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      INTEGER(KIND=jpim) IERR
      REAL(KIND=jprb), ALLOCATABLE ::                                   &
     &       ETAEC(:),   AHEC(:),   BHEC(:),                            &
     &       ETA(:),       AH(:),       BH(:),                          &
     &       PSU(:),    PSV(:),                                         &
     &     PSUEC(:),  PSVEC(:),    DTETA(:),                            &
     &       DFI(:),                                                    &
     &       LNPEC(:,:),    TVEC(:,:),                                  &
     &         PEC(:,:),    PUEC(:,:),                                  &
     &        PVEC(:,:),    PTEC(:,:),                                  &
     &        RHEC(:,:),    PHEC(:,:),                                  &
     &        FIEC(:,:), PTPBL(:,:),                                    &
     &       SCAPBL(:,:,:),                                             &
     &       RHPBL(:,:),    UPBL(:,:),                                  &
     &        VPBL(:,:),    PETA(:,:),                                  &
     &       PUETA(:,:),   PVETA(:,:),                                  &
     &         PEH(:,:),  PEHL(:,:),                                    &
     &          RH(:,:),      FI(:,:)

      INTEGER(KIND=jpim),ALLOCATABLE :: JBLTXX(:)
#else
! Use automatic or static arrays with OpenMP
      REAL(KIND=jprb) ::                                                &
     &     ETAEC(NLEVEC),   AHEC(NLEVEC+1),   BHEC(NLEVEC+1),           &
     &       ETA(NLEV),       AH(NLEV+1),       BH(NLEV+1),             &
     &       PSU(JPHOR),    PSV(JPHOR),                                 &
     &     PSUEC(JPHOR),  PSVEC(JPHOR),    DTETA(JPHOR),                &
     &       DFI(JPHOR),                                                &
     &       LNPEC(JPHOR,NLEVEC),    TVEC(JPHOR,NLEVEC),                &
     &         PEC(JPHOR,NLEVEC),    PUEC(JPHOR,NLEVEC),                &
     &        PVEC(JPHOR,NLEVEC),    PTEC(JPHOR,NLEVEC),                &
     &        RHEC(JPHOR,NLEVEC),    PHEC(JPHOR,NLEVEC+1),              &
     &        FIEC(JPHOR,NLEVEC+1), PTPBL(JPHOR,NLEV),                  &
     &       SCAPBL(JPHOR,NLEV,NSCA),                                   &
     &       RHPBL(JPHOR,NLEV),    UPBL(JPHOR,NLEV),                    &
     &        VPBL(JPHOR,NLEV),    PETA(JPHOR,NLEV),                    &
     &       PUETA(JPHOR,NLEV),   PVETA(JPHOR,NLEV),                    &
     &         PEH(JPHOR,NLEV+1),  PEHL(JPHOR,NLEV+1),                  &
     &          RH(JPHOR,NLEV),      FI(JPHOR,NLEV+1),                  &
     &        JBLTXX(JPHOR)
#endif
!
!
!     USE DOUBLE PRECISION IN CASE OF 32 BITS ONLY
!
      INTEGER(KIND=jpim) JLEV,JBLTEC,JPSCEC,JBLT,NHOR,JHOR,JHORP,JX,JY, &
     &        JL1,NOVBLT,JSBLT,JBLTX,JLEVEC,JSTART,JSTOP,JSUB,          &
     &        JLEN
      REAL(KIND=jprb) QSAT,ETAPBL,ETAPSC,EPSM1I,W1,W2,ZTV
      REAL(KIND=jprb)    ZMDI

      real(kind=jprb) ztvsec,ztvs,zps,zp

!$    integer(kind=jpim) :: omp_get_num_threads, omp_get_thread_num

!
!-----------------------------------------------------------------------
!*    SATURATION VAPOUR PRESSURE TABLES AND FUNCTIONS
!
#include "ESCOM.inc"
#include "ESAT.inc"
!
!
!***********************************************************************
!***********************************************************************
!*    ALLOCATE WORK SPACE
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      ALLOCATE(                                                         &
     &     ETAEC(NLEVEC),   AHEC(NLEVEC+1),   BHEC(NLEVEC+1),           &
     &       ETA(NLEV),       AH(NLEV+1),       BH(NLEV+1),             &
     &       PSU(JPHOR),    PSV(JPHOR),                                 &
     &     PSUEC(JPHOR),  PSVEC(JPHOR),    DTETA(JPHOR),                &
     &       DFI(JPHOR),                                                &
     &       LNPEC(JPHOR,NLEVEC),    TVEC(JPHOR,NLEVEC),                &
     &         PEC(JPHOR,NLEVEC),    PUEC(JPHOR,NLEVEC),                &
     &        PVEC(JPHOR,NLEVEC),    PTEC(JPHOR,NLEVEC),                &
     &        RHEC(JPHOR,NLEVEC),    PHEC(JPHOR,NLEVEC+1),              &
     &        FIEC(JPHOR,NLEVEC+1), PTPBL(JPHOR,NLEV),                  &
     &       SCAPBL(JPHOR,NLEV,NSCA),                                   &
     &       RHPBL(JPHOR,NLEV),    UPBL(JPHOR,NLEV),                    &
     &        VPBL(JPHOR,NLEV),    PETA(JPHOR,NLEV),                    &
     &       PUETA(JPHOR,NLEV),   PVETA(JPHOR,NLEV),                    &
     &         PEH(JPHOR,NLEV+1),  PEHL(JPHOR,NLEV+1),                  &
     &          RH(JPHOR,NLEV),      FI(JPHOR,NLEV+1),                  &
     &        JBLTXX(JPHOR),STAT=IERR)
!
      IF ( IERR /= 0 ) THEN
         WRITE(6,*)'Could not allocate workspace in etaeta'
         CALL ABORT
      ENDIF
#endif
!***********************************************************************
!***********************************************************************
!
!$omp parallel
!$    if ( omp_get_thread_num() == 0 ) then
!$       write(*,*) 'OpenMP threads in ETAETA:', omp_get_num_threads()
!$    endif
!$omp end parallel
      ZMDI = 99.e6_jprb
      JHORP = (JPRINT-1)*NLON + IPRINT
      EPSM1I = 1._jprb/EPSILO - 1._jprb
      ETAPBL = 0.80_jprb
      NOVBLT = 3
      ETAPSC = 0.5_jprb ! only look for layers to calculate HIRLAM ps if
                   ! eta-ecmwf.ge.etapsc
      NHOR = NLON*NLAT


!     0.2    PRESET ALL OUTPUT FIELDS TO 'MISSING DATA'.

      DO JHOR = 1, NHOR
         PS(JHOR)  = ZMDI
      ENDDO

      DO JLEV = 1, NLEV
         DO JHOR = 1, NHOR
            T(JHOR, JLEV) = ZMDI
            U(JHOR, JLEV) = ZMDI
            V(JHOR, JLEV) = ZMDI
            Q(JHOR, JLEV) = ZMDI
         ENDDO
      ENDDO
!
!
!***********************************************************************
!*     1.    PREPARATIONS
!
!-----------------------------------------------------------------------
!
!*     1.1   COMPUTE LARGE SCALE FULL ETA VALUES,
!*           FIND INDECES TO PLANETARY BOUNDARY LAYER TOP AND
!*           HIGHEST POSSIBLE LEVEL OF SMALL SCALE OROGRAPHY
!
       DO JLEV=1,NLEVEC
          ETAEC(JLEV) =AFEC(JLEV)/REFPRE + BFEC(JLEV)
       ENDDO
!
       DO JLEV=NLEVEC,1,-1
          IF( ETAEC(JLEV).GE.ETAPBL ) JBLTEC = JLEV
          IF( ETAEC(JLEV).GE.ETAPSC ) JPSCEC = JLEV
       ENDDO
!
!-----------------------------------------------------------------------
!*     1.2   FIND A:S AND B:S OF LARGE SCALE ETA HALF LEVELS
!
       AHEC(NLEVEC+1) = 0._jprb
       BHEC(NLEVEC+1) = 1._jprb
       DO JLEV=NLEVEC,2,-1
          AHEC(JLEV)=2._jprb*AFEC(JLEV) - AHEC(JLEV+1)
          IF(AFEC(JLEV).LT.AFEC(JLEV-1))THEN
             IF(AHEC(JLEV).GT.AFEC(JLEV-1).OR.AHEC(JLEV).LT.AFEC(JLEV)) &
     &            AHEC(JLEV)=0.5_jprb*(AFEC(JLEV-1)+AFEC(JLEV))
          ELSE
             IF(AHEC(JLEV).LT.AFEC(JLEV-1).OR.AHEC(JLEV).GT.AFEC(JLEV)) &
     &            AHEC(JLEV)=0.5_jprb*(AFEC(JLEV-1)+AFEC(JLEV))
          ENDIF
          BHEC(JLEV)=2._jprb*BFEC(JLEV) - BHEC(JLEV+1)
          IF(BFEC(JLEV).LT.BFEC(JLEV-1))THEN
             IF(BHEC(JLEV).GT.BFEC(JLEV-1).OR.BHEC(JLEV).LT.BFEC(JLEV)) &
     &            BHEC(JLEV)=0.5_jprb*(BFEC(JLEV-1)+BFEC(JLEV))
          ELSE
             IF(BHEC(JLEV).LT.BFEC(JLEV-1).OR.BHEC(JLEV).GT.BFEC(JLEV)) &
     &            BHEC(JLEV)=0.5_jprb*(BFEC(JLEV-1)+BFEC(JLEV))
          ENDIF
       ENDDO
       AHEC(1)        = 0._jprb
       BHEC(1)        = 0._jprb

!
!-----------------------------------------------------------------------
!*     1.2   FIND ETA FULL VALUES OF SMALL SCALE FIELD AND
!*           INDEX TO PLANETARY BOUNDARY LAYER TOP
!
       DO JLEV=1,NLEV
          ETA(JLEV) =  AF(JLEV)/REFPRE + BF(JLEV)
       ENDDO
       DO JLEV=NLEV,1,-1
          IF( ETA(JLEV).GT.ETAPBL ) JBLT = JLEV
       ENDDO
!
!-----------------------------------------------------------------------
!*     1.2   FIND A:S AND B:S OF SMALL SCALE ETA HALF LEVELS
!
       AH(NLEV+1) = 0._jprb
       BH(NLEV+1) = 1._jprb
       DO JLEV=NLEV,1,-1
          AH(JLEV) = MAX(2._jprb*AF(JLEV) - AH(JLEV+1), 0.0_jprb)
          BH(JLEV) = MAX(2._jprb*BF(JLEV) - BH(JLEV+1), 0.0_jprb)
       ENDDO
!
!-----------------------------------------------------------------------
!
       IF( LPRINT ) THEN
          WRITE(LUNPRN,*)' ETAEC=',(ETAEC(JLEV),JLEV=1,NLEVEC)
          WRITE(LUNPRN,*)' JBLTEC=',JBLTEC,' JPSCEC=',JPSCEC
          WRITE(LUNPRN,*)' AHEC=',(AHEC(JLEV),JLEV=1,NLEVEC+1)
          WRITE(LUNPRN,*)' BHEC=',(BHEC(JLEV),JLEV=1,NLEVEC+1)
          WRITE(LUNPRN,*)' ETA=',(ETA(JLEV),JLEV=1,NLEV)
          WRITE(LUNPRN,*)' JBLT=',JBLT
       ENDIF
!
!-----------------------------------------------------------------------
!*     1.3   COMPUTE PRELIMINARY SURFACE PRESSURE OF SMALL
!*           SCALE T AND Q- POINTS
!
!-----------------------------------------------------------------------
!
!*           DO THE CALCULATIONS FOR JPHOR POINTS AT A TIME
!*           IN ORDER TO SAVE WORKSPACE and ease OpenMP work sharing
!
!***********************************************************************
!***********************************************************************
!
       NBLKS = (NHOR - 1)/JPHOR + 1
!$omp parallel do private(jblk,jstart,jstop,jsub,jlen,jlev,jhor,nend),  &
!$omp& private(lnpec,tvec,phec,fiec,ztvsec,ztvs,zps,zp,ztv)
       DO JBLK = 1, NBLKS
         JSTART = (JBLK-1)*JPHOR + 1
         NEND = MIN(JSTART+JPHOR-1,NHOR)
  132    CONTINUE
 1331    CONTINUE
         IF (JSTART .LT. NEND .AND. (PSEC(JSTART) .GE. ZMDI             &
     &       .OR. UEC(JSTART, 1) .GE. ZMDI                              &
     &       .OR. VEC(JSTART, 1) .GE. ZMDI) ) THEN
            JSTART = JSTART + 1
            GOTO 1331
         ENDIF
         JSTOP = JSTART + 1
 1332    CONTINUE
         IF (JSTOP .LE. NEND .AND. JSTOP - JSTART .LT. JPHOR) THEN
            IF (PSEC(JSTOP) .LT. ZMDI .AND. UEC(JSTOP, 1) .LT. ZMDI     &
     &          .AND. VEC(JSTOP, 1) .LT. ZMDI) THEN
               JSTOP = JSTOP + 1
               GOTO 1332
            ENDIF
         ENDIF
!
         JSTOP = JSTOP - 1
         JSUB  = JSTART - 1
         JLEN  = JSTOP - JSTART + 1
!
!-----------------------------------------------------------------------
!*          1.3.1 FIND LOGARITHS OF PRESSURE AND VIRTUAL
!*           TEMPERATURES NEEDED OR TEMPERATURE INTERPOLATION
!*                AND EXTRAPOLATION
!
         DO JLEV=1,NLEVEC
            DO JHOR=JSTART,JSTOP
!
               LNPEC(JHOR-JSUB,JLEV) = LOG( AFEC(JLEV) +                &
     &              BFEC(JLEV)*PSEC(JHOR) )
!
               TVEC(JHOR-JSUB,JLEV) = (1._jprb + EPSM1I*QEC(JHOR,JLEV))*&
     &              TEC(JHOR,JLEV)
!
            ENDDO
         ENDDO
!
!-----------------------------------------------------------------------
!*          1.3.2 FIND PRESSURES NEEDED FOR GEOPOTENTIAL
!*                CALCULATION
!
         DO JLEV=2,NLEVEC+1
            DO JHOR=JSTART,JSTOP
               PHEC(JHOR-JSUB,JLEV) = AHEC(JLEV) + BHEC(JLEV)*PSEC(JHOR)
            ENDDO
         ENDDO
!
!-----------------------------------------------------------------------
!*          1.3.3 FIND GEOPOTENTIALS NEEDED FOR SURFACE PRESSURE
!*                CALCULATIONS
!
         DO JHOR=JSTART,JSTOP
            FIEC(JHOR-JSUB,NLEVEC+1) = FISEC(JHOR)
         ENDDO
!
         DO JLEV=NLEVEC,2,-1
            DO JHOR=JSTART,JSTOP
               FIEC(JHOR-JSUB,JLEV) = FIEC(JHOR-JSUB,JLEV+1) +          &
     &              RAIR*TVEC(JHOR-JSUB,JLEV)*                          &
     &              LOG( PHEC(JHOR-JSUB,JLEV+1)/                        &
     &              PHEC(JHOR-JSUB,JLEV))
            ENDDO
         ENDDO
!
!-----------------------------------------------------------------------
      do jhor=jstart,jstop
        if( fis(jhor).le.fisec(jhor) ) then
          ztvsec = tvec(jhor-jsub,nlevec) +                             &
     &  ( log(psec(jhor)) - lnpec(jhor-jsub,nlevec) )/                  &
     &  ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*        &
     &  ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ztvs   =  ztvsec +                                            &
     &      ( fisec(jhor) - fis(jhor) )/gravit*0.0065_jprb
          ps(jhor) = psec(jhor)*                                        &
     &                 exp(  ( fisec(jhor) - fis(jhor) )/               &
     &                      (  RAIR*0.5_jprb*(ztvsec+ztvs)  )      )
        end if
      end do
!
      do jhor= jstart,jstop
        if( fis(jhor).le.fiec(jhor-jsub,nlevec) .and.                   &
     &      fis(jhor).gt.fiec(jhor-jsub,nlevec+1)     ) then
          zps = phec(jhor-jsub,nlevec+1)*                               &
     &          exp( ( - fis(jhor) + fiec(jhor-jsub,nlevec+1) )/        &
     &                    (RAIR*tvec(jhor-jsub,nlevec))  )
          zp = 0.5_jprb*( zps + phec(jhor-jsub,nlevec+1) )
          ztv = tvec(jhor-jsub,nlevec) +                                &
     &        ( log(zp) - lnpec(jhor-jsub,nlevec) )/                    &
     &        ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*  &
     &          ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ps(jhor) =                                                    &
     &           phec(jhor-jsub,nlevec+1)*                              &
     &           exp( ( - fis(jhor) + fiec(jhor-jsub,nlevec+1) )/       &
     &                 (RAIR*ztv)  )
        end if
      end do
!
      do jlev=nlevec-1,max(jpscec-1_jpim,1_jpim),-1
        do jhor= jstart,jstop
          if( fis(jhor).le.fiec(jhor-jsub,jlev) .and.                   &
     &        fis(jhor).gt.fiec(jhor-jsub,jlev+1)     ) then
            zps = phec(jhor-jsub,jlev+1)*                               &
     &            exp( ( - fis(jhor) + fiec(jhor-jsub,jlev+1) )/        &
     &                       (RAIR*tvec(jhor-jsub,jlev))  )
            zp = 0.5_jprb*( zps + phec(jhor-jsub,jlev+1) )
            ztv = tvec(jhor-jsub,jlev) +                                &
     &          ( log(zp) - lnpec(jhor-jsub,jlev) )/                    &
     &          ( lnpec(jhor-jsub,jlev+1) - lnpec(jhor-jsub,jlev) )*    &
     &            ( tvec(jhor-jsub,jlev+1) - tvec(jhor-jsub,jlev) )
            ps(jhor) =                                                  &
     &             phec(jhor-jsub,jlev+1)*                              &
     &             exp( ( - fis(jhor) + fiec(jhor-jsub,jlev+1) )/       &
     &                   (RAIR*ztv)  )
          end if
        end do
      end do
!
!-----------------------------------------------------------------------
!*          1.3.6 FIND 500 HPA GEOPOTENTIALS
!
      IF( LPSMOD ) THEN
         DO JLEV=NLEVEC,2,-1
            DO JHOR=JSTART,JSTOP
               IF( PHEC(JHOR-JSUB,JLEV) .LT. 50000._jprb .AND.          &
     &             PHEC(JHOR-JSUB,JLEV+1) .GE. 50000._jprb ) THEN
                  FI500(JHOR) =                                         &
     &                 ( LOG(PHEC(JHOR-JSUB,JLEV+1)/50000._jprb)*       &
     &                 FIEC(JHOR-JSUB,JLEV) +                           &
     &                 LOG(50000._jprb/PHEC(JHOR-JSUB,JLEV))*           &
     &                 FIEC(JHOR-JSUB,JLEV+1) )/                        &
     &                 LOG(PHEC(JHOR-JSUB,JLEV+1)/PHEC(JHOR-JSUB,JLEV))
               ENDIF
            ENDDO
         ENDDO
      ENDIF
!
!-----------------------------------------------------------------------
!
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.                            &
     &                 JHORP.LE.JSTOP    ) THEN
         WRITE(LUNPRN,*)' LNPEC=',                                      &
     &       (LNPEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' TVEC=',                                       &
     &       (TVEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PHEC=',                                       &
     &       (PHEC(JHORP-JSUB,JLEV),JLEV=2,NLEVEC+1)
         WRITE(LUNPRN,*)' FIEC=',                                       &
     &       (FIEC(JHORP-JSUB,JLEV),JLEV=2,NLEVEC+1)
      ENDIF
!
!-----------------------------------------------------------------------
!
      IF( JSTOP.LT.NEND ) THEN
         JSTART = JSTOP + 1
         GOTO 132
      ENDIF
! end of this JBLK
      ENDDO
!$omp end parallel do
!
!***********************************************************************
!***********************************************************************
!
      DO JHOR=1,NHOR
         PSPREL(JHOR) = PS(JHOR)
      ENDDO
!
!-----------------------------------------------------------------------
!
      IF( LPRINT ) THEN
         WRITE(LUNPRN,*)' PSLAM=',PS(JHORP)
         WRITE(LUNPRN,*)' FI500EC=',FI500(JHORP)
      ENDIF
!
!***********************************************************************
!***********************************************************************
!*      DO THE REST OF THE CALCULATIONS FOR JPHOR POINTS AT A TIME
!*      IN ORDER TO SAVE WORKSPACE and ease OpenMP work sharing
!
!$omp parallel do private(jblk,jstart,jstop,jsub,jlen,jlev,jhor,nend),  &
!$omp& private(jx,jy,jbltxx,jsblt,jl1,jlevec,jsca,jbltx),               &
!$omp& private(psu,psv,psuec,psvec,dteta,dfi,pec,puec,pvec,ptec,rhec),  &
!$omp& private(ptpbl,scapbl,rhpbl,upbl,vpbl,peta,pueta,pveta,peh,pehl), &
!$omp& private(rh,fi,qsat,w1,w2,ztv)
       DO JBLK = 1, NBLKS
         JSTART = (JBLK-1)*JPHOR + 1
         NEND = MIN(JSTART+JPHOR-1,NHOR)
 199     CONTINUE
 1991    CONTINUE
         IF (JSTART .LT. NEND .AND. (PSEC(JSTART) .GE. ZMDI             &
     &        .OR. UEC(JSTART, 1) .GE. ZMDI                             &
     &        .OR. VEC(JSTART, 1) .GE. ZMDI) ) THEN
            JSTART = JSTART + 1
            GOTO 1991
         ENDIF
         JSTOP = JSTART + 1
 1992    CONTINUE
         IF (JSTOP .LE. NEND .AND. JSTOP - JSTART .LT. JPHOR) THEN
            IF (PSEC(JSTOP) .LT. ZMDI .AND. UEC(JSTOP, 1) .LT. ZMDI     &
     &           .AND. VEC(JSTOP, 1) .LT. ZMDI) THEN
               JSTOP = JSTOP + 1
               GOTO 1992
            ENDIF
         ENDIF
!
         JSTOP = JSTOP - 1
         JSUB  = JSTART - 1
         JLEN  = JSTOP - JSTART + 1
!
!-----------------------------------------------------------------------
!*      2. SURFACE PRESSURE VALUES ARE INTERPOLATED TO THE STAGGERED
!*       U- AND V- GRIDPOINTS (IN CASE OF C-GRID)
!
         IF( ARAKAWA.EQ.'a' .OR. ARAKAWA.EQ.'A' ) THEN
!
            DO JHOR=JSTART,JSTOP
               PSUEC(JHOR-JSUB) = PSEC(JHOR)
               PSVEC(JHOR-JSUB) = PSEC(JHOR)
               PSU(JHOR-JSUB) = PS(JHOR)
               PSV(JHOR-JSUB) = PS(JHOR)
            ENDDO
!
         ELSE IF( ARAKAWA.EQ.'c' .OR. ARAKAWA.EQ.'C' ) THEN
!
            DO JHOR=JSTART,JSTOP
!
               JY = (JHOR-1)/NLON + 1
               JX = JHOR - (JY-1)*NLON
!
               IF( JX.EQ.NLON ) THEN
                  PSU(JHOR-JSUB) =PS(JHOR)
                  PSUEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE IF (PSEC(JHOR+1) .GE. ZMDI) THEN
                  PSU(JHOR-JSUB) =PS(JHOR)
                  PSUEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE
                  PSU(JHOR-JSUB) = 0.5_jprb*(PS(JHOR)                   &
     &                 + PS(JHOR+1) )
                  PSUEC(JHOR-JSUB) = 0.5_jprb*( PSEC(JHOR)              &
     &                 + PSEC(JHOR+1) )
               ENDIF
!
               IF( JY.EQ.NLAT ) THEN
                  PSV(JHOR-JSUB) =PS(JHOR)
                  PSVEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE IF (PSEC(JHOR+NLON) .GE. ZMDI) THEN
                  PSV(JHOR-JSUB) =PS(JHOR)
                  PSVEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE
                  PSV(JHOR-JSUB) = 0.5_jprb*(PS(JHOR)                   &
     &                 + PS(JHOR+NLON) )
                  PSVEC(JHOR-JSUB) = 0.5_jprb*( PSEC(JHOR)              &
     &                 + PSEC(JHOR+NLON) )
               ENDIF
!
            ENDDO
!
         ELSE
!
            WRITE(6,*)' ARAKAWA ',ARAKAWA,'-GRID NOT DEFINED IN ETAETA!'
            CALL ABORT
!
         ENDIF
!
!***********************************************************************
!*     3. COMPUTE INPUT PRESSURES, POTENTIAL TEMPERATURES AND
!*          RELATIVE HUMIDITIES
!
      DO JLEV=1,NLEVEC
         DO JHOR=JSTART,JSTOP
            PEC(JHOR-JSUB,JLEV)  = AFEC(JLEV) +                         &
     &           BFEC(JLEV)*PSEC(JHOR)
            PUEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +                         &
     &           BFEC(JLEV)*PSUEC(JHOR-JSUB)
            PVEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +                         &
     &           BFEC(JLEV)*PSVEC(JHOR-JSUB)
            PTEC(JHOR-JSUB,JLEV) = TEC(JHOR,JLEV)*                      &
     &           (REFPRE/PEC(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
            RHEC(JHOR-JSUB,JLEV)=1.0E-05_jprb
            QSAT = EPSILO*ESATW(MAX(TEC(JHOR,JLEV),100.0_jprb))/        &
     &           PEC(JHOR-JSUB,JLEV)
            IF (QSAT .GT. 1.0E-05_jprb) RHEC(JHOR-JSUB,JLEV)=           &
     &        MAX(MIN(QEC(JHOR,JLEV)/QSAT,1._jprb),RHEC(JHOR-JSUB,JLEV))
         ENDDO
      ENDDO
!
!***********************************************************************
!*   4.0 TEST PRINT OF INPUT FIELDS
!
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.                            &
     &                 JHORP.LE.JSTOP    ) THEN
         WRITE(LUNPRN,*)' TEC=',                                        &
     &         (TEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' UEC=',                                        &
     &         (UEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' VEC=',                                        &
     &         (VEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' QEC=',                                        &
     &         (QEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PEC=',                                        &
     &         (PEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PUEC=',                                       &
     &         (PUEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PVEC=',                                       &
     &         (PVEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PTEC=',                                       &
     &         (PTEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' RHEC=',                                       &
     &         (RHEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
      ENDIF
!
!***********************************************************************
!*       5. INTERPOLATE IN BOUNDARY LAYER WITH ETA
!*          AS VERTICAL COORDINATE
!
      JSBLT = MAX(1_JPIM,JBLT-NOVBLT)
      DO JLEV=JSBLT,NLEV
!
         IF( ETA(JLEV).LE.ETAEC(1) ) THEN
            JL1 = 1
            W1 = 1._jprb
            W2 = 0._jprb
         ELSE IF( ETA(JLEV).GE.ETAEC(NLEVEC) ) THEN
            JL1 = NLEVEC - 1
            W1 = 0._jprb
            W2 = 1._jprb
         ELSE
            DO JLEVEC=1,NLEVEC-1
               IF( ETA(JLEV).GE.ETAEC(JLEVEC) .AND.                     &
     &              ETA(JLEV).LT.ETAEC(JLEVEC+1) ) THEN
                  JL1 = JLEVEC
                  W2 = LOG(       ETA(JLEV)/ETAEC(JLEVEC) )/            &
     &                 LOG( ETAEC(JLEVEC+1)/ETAEC(JLEVEC) )
                  W1 = 1._jprb - W2
               ENDIF
            ENDDO
         ENDIF
!
         DO JHOR=JSTART,JSTOP
            PTPBL(JHOR-JSUB,JLEV) = W1*PTEC(JHOR-JSUB,JL1) +            &
     &           W2*PTEC(JHOR-JSUB,JL1+1)
            RHPBL(JHOR-JSUB,JLEV) = W1*RHEC(JHOR-JSUB,JL1) +            &
     &           W2*RHEC(JHOR-JSUB,JL1+1)
!
            DO JSCA = 1,NSCA
               SCAPBL(JHOR-JSUB,JLEV,JSCA)=                             &
     &              W1*SCAEC(JHOR,JL1  ,JSCA) +                         &
     &              W2*SCAEC(JHOR,JL1+1,JSCA)
            ENDDO
!
            UPBL(JHOR-JSUB,JLEV)  = W1*UEC(JHOR,JL1) +                  &
     &           W2*UEC(JHOR,JL1+1)
            VPBL(JHOR-JSUB,JLEV)  = W1*VEC(JHOR,JL1) +                  &
     &           W2*VEC(JHOR,JL1+1)
         ENDDO
!
      ENDDO
!
!
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.                            &
     &                 JHORP.LE.JSTOP         ) THEN
!
         WRITE(LUNPRN,*)'  PT=',                                        &
     &         (PTPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  RH=',                                        &
     &         (RHPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  U=',                                         &
     &         (UPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  V=',                                         &
     &         (VPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
!
      ENDIF
!
!***********************************************************************
!*       6. COMPUTE PRESSURES FOR SMALL-SCALE FIELDS AND
!*          INTERPOLATE IN FREE ATMOSPHERE WITH PRESSURE
!*          AS VERTICAL COORDINATE
!
      DO JLEV=1,NLEV
         DO JHOR=JSTART,JSTOP
            PETA(JHOR-JSUB,JLEV)   = AF(JLEV) + BF(JLEV)*PS(JHOR)
            PUETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSU(JHOR-JSUB)
            PVETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSV(JHOR-JSUB)
            PEH(JHOR-JSUB,JLEV+1)  = AH(JLEV+1) + BH(JLEV+1)*PS(JHOR)
            PEHL(JHOR-JSUB,JLEV+1) =  LOG( PEH(JHOR-JSUB,JLEV+1) )
         ENDDO
      ENDDO
!
      DO JLEV=1,JBLT
!
         DO JSCA = 1, NSCA
!
            IF ( INTPM(JSCA) /= 0 ) CYCLE
!
            CALL VINT(JSTART,JSTOP,NLEVEC,SCAEC(:,:,JSCA),KDIM1,   0,   &
     &                                 PEC,        JPHOR,    JSUB,      &
     &                         SCA(:,JLEV,JSCA),KDIM1,       0,         &
     &                        PETA(:,JLEV),        JPHOR,    JSUB)
!
         ENDDO
!
         CALL VINT(JSTART,JSTOP,NLEVEC,UEC,KDIM1,      0,               &
     &                                PUEC,        JPHOR,    JSUB,      &
     &                           U(:,JLEV),KDIM1,      0,               &
     &                       PUETA(:,JLEV),        JPHOR,    JSUB)
!
         CALL VINT(JSTART,JSTOP,NLEVEC,VEC,KDIM1,      0,               &
     &                                PVEC,        JPHOR,    JSUB,      &
     &                           V(:,JLEV),KDIM1,      0,               &
     &                       PVETA(:,JLEV),        JPHOR,    JSUB)
!
      ENDDO
!
      call prep_vintgr(jlen,nlev,nlevec,                                &
     &                  af,bf,afec,bfec,                                &
     &                    ps(jstart:jstop),                             &
     &                  psec(jstart:jstop))
!
      call vintgr(jlen,nlev,nlevec,                                     &
     &                     t(jstart:jstop,:),                           &
     &                   tec(jstart:jstop,:))
!
      call vintgr(jlen,nlev,nlevec,                                     &
     &                    rh(1:jlen,:),                                 &
     &                  rhec(1:jlen,:))
!
      DO JSCA = 1, NSCA

         SELECT CASE( INTPM(JSCA))
         CASE(-1)
!        Set constant
         sca(jstart:jstop,:,jsca) = 0._jprb
         CASE( 0)
!        This case is done abowe
         CASE( 1)
!        Integrate
         call vintgr(jlen,nlev,nlevec,                                  &
     &                 sca(jstart:jstop,:,jsca),                        &
     &               scaec(jstart:jstop,:,jsca))

         CASE DEFAULT
            WRITE(6,*)'No such interpolation method implememented'
            CALL ABORT
         END SELECT
!
      ENDDO
!
      call clear_vintgr
!
!
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.                            &
     &                 JHORP.LE.JSTOP         ) THEN
!
         WRITE(6,*)' PETA=',                                            &
     &        (PETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PUETA=',                                           &
     &        (PUETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PVETA=',                                           &
     &        (PVETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PEH=',                                             &
     &        (PEH(JHORP-JSUB,JLEV),JLEV=2,NLEV+1)
         WRITE(6,*)' PEHL=',                                            &
     &        (PEHL(JHORP-JSUB,JLEV),JLEV=2,NLEV+1)
         WRITE(6,*)' T=',                                               &
     &        (T(JHORP,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' RH=',                                              &
     &        (RH(JHORP-JSUB,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' U=',                                               &
     &        (U(JHORP,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' V=',                                               &
     &        (V(JHORP,JLEV),JLEV=1,JBLT)
!
      ENDIF
!
!***********************************************************************
!*       7. COMPUTE BOUNDARY LAYER TEMPERATURE CORRECTION FACTOR
!*          AND MERGE BOUNDARY LAYER AND FREE ATMOSPHERE
!*          PROFILES
!
      DO JHOR=JSTART,JSTOP
         JBLTXX(JHOR-JSUB) = JBLT
      ENDDO
!
      DO JLEV=JBLT-1,JSBLT,-1
         DO JHOR=JSTART,JSTOP
            IF( PETA(JHOR-JSUB,JLEV).GT.PEC(JHOR-JSUB,JBLTEC) )         &
     &           JBLTXX(JHOR-JSUB) = JLEV
         ENDDO
      ENDDO
!
      DO JHOR=JSTART,JSTOP
         JBLTX = JBLTXX(JHOR-JSUB)
         DTETA(JHOR-JSUB) = T(JHOR,JBLTX)*                              &
     &        (REFPRE/PETA(JHOR-JSUB,JBLTX))**(RAIR/CPAIR)              &
     &        - PTPBL(JHOR-JSUB,JBLTX)
      ENDDO
!
      DO JLEV=JSBLT,NLEV
         DO JHOR=JSTART,JSTOP
            IF( JLEV.GE.JBLTXX(JHOR-JSUB)  )THEN
               T(JHOR,JLEV) = (PTPBL(JHOR-JSUB,JLEV)+DTETA(JHOR-JSUB))/ &
     &              (REFPRE/PETA(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
               RH(JHOR-JSUB,JLEV) = RHPBL(JHOR-JSUB,JLEV)

               DO JSCA=1,NSCA
                  SCA(JHOR,JLEV,JSCA) = SCAPBL(JHOR-JSUB,JLEV,JSCA)
               ENDDO

               U(JHOR,JLEV) = UPBL(JHOR-JSUB,JLEV)
               V(JHOR,JLEV) = VPBL(JHOR-JSUB,JLEV)
            ENDIF
         ENDDO
      ENDDO
!
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.                            &
     &                 JHORP.LE.JSTOP      ) THEN
         WRITE(LUNPRN,*)' DTETA=',DTETA(JHORP-JSUB)
         WRITE(LUNPRN,*)' T=',                                          &
     &        (T(JHORP,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' RH=',                                         &
     &        (RH(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' U=',                                          &
     &        (U(JHORP,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' V=',                                          &
     &        (V(JHORP,JLEV),JLEV=1,NLEV)
      ENDIF
!
!***********************************************************************
!*       8. COMPUTE 500 HPA GEOPOTENTIAL FROM INTERPOLATED PROFILE,
!*          COMPARE WITH LARGE SCALE 500 HPA GEOPOTENTIAL AND
!*          CORRECT SURFACE PRESSURE SO THAT LARGE SCALE  AND
!*          SMALL SCALE GEOPOTENTIALS AGREE
!
      IF( LPSMOD ) THEN
!
         DO JHOR=JSTART,JSTOP
            FI(JHOR-JSUB,NLEV+1) = FIS(JHOR)
         ENDDO
!
         DO JLEV=NLEV,2,-1
            DO JHOR=JSTART,JSTOP
               QSAT = EPSILO*ESATW(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
               Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
               FI(JHOR-JSUB,JLEV) = FI(JHOR-JSUB,JLEV+1) +              &
     &              RAIR*(1._jprb+EPSM1I*Q(JHOR,JLEV))*T(JHOR,JLEV)*    &
     &              ( PEHL(JHOR-JSUB,JLEV+1) - PEHL(JHOR-JSUB,JLEV) )
            ENDDO
         ENDDO
!
         DO JLEV=NLEV,2,-1
            DO JHOR=JSTART,JSTOP
               IF( PEH(JHOR-JSUB,JLEV) .LT. 50000._jprb .AND.           &
     &              PEH(JHOR-JSUB,JLEV+1) .GE. 50000._jprb ) THEN
                  DFI(JHOR-JSUB) = FI500(JHOR) -                        &
     &                 (LOG(PEH(JHOR-JSUB,JLEV+1)/50000._jprb)*         &
     &                 FI(JHOR-JSUB,JLEV) +                             &
     &                 LOG(50000._jprb/PEH(JHOR-JSUB,JLEV))*            &
     &                 FI(JHOR-JSUB,JLEV+1) )/                          &
     &                 LOG(PEH(JHOR-JSUB,JLEV+1)/PEH(JHOR-JSUB,JLEV))
               ENDIF
            ENDDO
         ENDDO
!
         DO JHOR=JSTART,JSTOP
            ZTV=(1._jprb+EPSM1I*Q(JHOR,NLEV))*T(JHOR,NLEV)
            PS(JHOR) = PS(JHOR)*                                        &
     &           EXP( DFI(JHOR-JSUB)/(RAIR*ZTV) )
         ENDDO
!
         IF( LPRINT .AND. JHORP.GE.JSTART .AND.                         &
     &                    JHORP.LE.JSTOP         ) THEN
            WRITE(LUNPRN,*)' Q=',                                       &
     &             (Q(JHORP,JLEV),JLEV=1,NLEV)
            WRITE(LUNPRN,*)' FI=',                                      &
     &             (FI(JHORP-JSUB,JLEV),JLEV=1,NLEV+1)
            WRITE(LUNPRN,*)' DFI=',DFI(JHORP-JSUB)
            WRITE(LUNPRN,*)' PS=',PS(JHORP)
         ENDIF
!
      ENDIF
!-----------------------------------------------------------------
!*       9. COMPUTE CORRECTED PRESSURES AND
!*          CONVERT RELATIVE HUMIDITIES TO SPECIFIC HUMIDITIES
!
      DO JLEV=1,NLEV
         DO JHOR=JSTART,JSTOP
            PETA(JHOR-JSUB,JLEV) =  AF(JLEV) + BF(JLEV)*PS(JHOR)
            QSAT = EPSILO*ESATW(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
            Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
         ENDDO
      ENDDO
!
!----------------------------------------------------------------------
!
      IF( JSTOP.LT.NEND ) THEN
         JSTART = JSTOP + 1
         GOTO 199
      ENDIF
!end of this JBLK
      ENDDO
!$omp end parallel do
!
!***********************************************************************
!***********************************************************************
!
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      DEALLOCATE(                                                       &
     &     ETAEC,   AHEC,   BHEC,                                       &
     &       ETA,       AH,       BH,                                   &
     &       PSU,    PSV,                                               &
     &     PSUEC,  PSVEC,    DTETA,                                     &
     &       DFI,                                                       &
     &       LNPEC,    TVEC,                                            &
     &         PEC,    PUEC,                                            &
     &        PVEC,    PTEC,                                            &
     &        RHEC,    PHEC,                                            &
     &        FIEC, PTPBL,                                              &
     &       SCAPBL,                                                    &
     &       RHPBL,    UPBL,                                            &
     &        VPBL,    PETA,                                            &
     &       PUETA,   PVETA,                                            &
     &         PEH,  PEHL,                                              &
     &          RH,      FI,                                            &
     &        JBLTXX)
#endif

      RETURN
!
      END SUBROUTINE ETAETA_NEW
