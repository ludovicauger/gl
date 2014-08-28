      SUBROUTINE ETAETA_NEW(KDIM1,NLON,NLAT,NSCA,
     X                  ARAKAWA,REFPRE,LPSMOD,
     X                  NLEVEC,AFEC,BFEC,FISEC,PSEC,TEC,UEC,VEC,QEC,
     X                  SCAEC,
     X                  NLEV,  AF,  BF,  FIS,  PS,  T,  U,  V,  Q,
     X                  SCA,
     X                  PSPREL,FI500,LPRINT,IPRINT,JPRINT,LUNPRN,
     X                  INTPM)
C
      USE glkind,    ONLY : jpim,jprb
      USE konstants, ONLY : gravit,rair,cpair,epsilo
      USE INTEGRATION

      IMPLICIT NONE
C
      INTEGER(KIND=jpim) KDIM1,NLON,NLAT,NSCA
      CHARACTER*1 ARAKAWA
      REAL(KIND=jprb) REFPRE
      LOGICAL LPSMOD
      INTEGER(KIND=jpim) NLEVEC
      REAL(KIND=jprb)    AFEC(NLEVEC),BFEC(NLEVEC),
     X         FISEC(KDIM1),
     X          PSEC(KDIM1),
     X           TEC(KDIM1,NLEVEC),
     X           UEC(KDIM1,NLEVEC),
     X           VEC(KDIM1,NLEVEC),
     X           QEC(KDIM1,NLEVEC),
     X          SCAEC(KDIM1,NLEVEC,NSCA)
      INTEGER(KIND=jpim) NLEV,
     X        INTPM(NSCA)
      REAL(KIND=jprb)    AF(NLEV),BF(NLEV),
     X         FIS(KDIM1),
     X          PS(KDIM1),
     X           T(KDIM1,NLEV),
     X           U(KDIM1,NLEV),
     X           V(KDIM1,NLEV),
     X           Q(KDIM1,NLEV),
     X         SCA(KDIM1,NLEV,NSCA),
     X      PSPREL(KDIM1),
     X       FI500(KDIM1)
      LOGICAL LPRINT
      INTEGER(KIND=jpim) IPRINT,JPRINT,LUNPRN
C
C-----------------------------------------------------------------------
C
C*  WORK SPACE

C
      INTEGER(KIND=jpim) JPHOR,JSCA,JBLK,NBLKS,NEND
      PARAMETER (JPHOR=1000)
C
!     If you don't like the use of automatic arrays instead of
!     allocatables you can define the symbol below in your config file
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      INTEGER(KIND=jpim) IERR
      REAL(KIND=jprb), ALLOCATABLE ::
     X       ETAEC(:),   AHEC(:),   BHEC(:),
     X       ETA(:),       AH(:),       BH(:),
     X       PSU(:),    PSV(:),
     X     PSUEC(:),  PSVEC(:),    DTETA(:),
     X       DFI(:),
     X       LNPEC(:,:),    TVEC(:,:),
     X         PEC(:,:),    PUEC(:,:),
     X        PVEC(:,:),    PTEC(:,:),
     X        RHEC(:,:),    PHEC(:,:),
     X        FIEC(:,:), PTPBL(:,:),
     X       SCAPBL(:,:,:),
     X       RHPBL(:,:),    UPBL(:,:),
     X        VPBL(:,:),    PETA(:,:),
     X       PUETA(:,:),   PVETA(:,:),
     X         PEH(:,:),  PEHL(:,:),
     X          RH(:,:),      FI(:,:)

      INTEGER(KIND=jpim),ALLOCATABLE :: JBLTXX(:)
#else
! Use automatic or static arrays with OpenMP
      REAL(KIND=jprb) ::
     X     ETAEC(NLEVEC),   AHEC(NLEVEC+1),   BHEC(NLEVEC+1),
     X       ETA(NLEV),       AH(NLEV+1),       BH(NLEV+1),
     X       PSU(JPHOR),    PSV(JPHOR),
     X     PSUEC(JPHOR),  PSVEC(JPHOR),    DTETA(JPHOR),
     X       DFI(JPHOR),
     X       LNPEC(JPHOR,NLEVEC),    TVEC(JPHOR,NLEVEC),
     X         PEC(JPHOR,NLEVEC),    PUEC(JPHOR,NLEVEC),
     X        PVEC(JPHOR,NLEVEC),    PTEC(JPHOR,NLEVEC),
     X        RHEC(JPHOR,NLEVEC),    PHEC(JPHOR,NLEVEC+1),
     X        FIEC(JPHOR,NLEVEC+1), PTPBL(JPHOR,NLEV),
     X       SCAPBL(JPHOR,NLEV,NSCA),
     X       RHPBL(JPHOR,NLEV),    UPBL(JPHOR,NLEV),
     X        VPBL(JPHOR,NLEV),    PETA(JPHOR,NLEV),
     X       PUETA(JPHOR,NLEV),   PVETA(JPHOR,NLEV),
     X         PEH(JPHOR,NLEV+1),  PEHL(JPHOR,NLEV+1),
     X          RH(JPHOR,NLEV),      FI(JPHOR,NLEV+1),
     X        JBLTXX(JPHOR)
#endif
C
C
C     USE DOUBLE PRECISION IN CASE OF 32 BITS ONLY
C
      INTEGER(KIND=jpim) JLEV,JBLTEC,JPSCEC,JBLT,NHOR,JHOR,JHORP,JX,JY,
     X        JL1,NOVBLT,JSBLT,JBLTX,JLEVEC,JSTART,JSTOP,JSUB,
     X        JLEN
      REAL(KIND=jprb) QSAT,ETAPBL,ETAPSC,EPSM1I,W1,W2,ZTV
      REAL(KIND=jprb)    ZMDI

      real(kind=jprb) ztvsec,ztvs,zps,zp

!$    integer(kind=jpim) :: omp_get_num_threads, omp_get_thread_num

C
C-----------------------------------------------------------------------
C*    SATURATION VAPOUR PRESSURE TABLES AND FUNCTIONS
C
#include "ESCOM.inc"
#include "ESAT.inc"
C
C
C***********************************************************************
C***********************************************************************
C*    ALLOCATE WORK SPACE
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      ALLOCATE(
     X     ETAEC(NLEVEC),   AHEC(NLEVEC+1),   BHEC(NLEVEC+1),
     X       ETA(NLEV),       AH(NLEV+1),       BH(NLEV+1),
     X       PSU(JPHOR),    PSV(JPHOR),
     X     PSUEC(JPHOR),  PSVEC(JPHOR),    DTETA(JPHOR),
     X       DFI(JPHOR),
     X       LNPEC(JPHOR,NLEVEC),    TVEC(JPHOR,NLEVEC),
     X         PEC(JPHOR,NLEVEC),    PUEC(JPHOR,NLEVEC),
     X        PVEC(JPHOR,NLEVEC),    PTEC(JPHOR,NLEVEC),
     X        RHEC(JPHOR,NLEVEC),    PHEC(JPHOR,NLEVEC+1),
     X        FIEC(JPHOR,NLEVEC+1), PTPBL(JPHOR,NLEV),
     X       SCAPBL(JPHOR,NLEV,NSCA),
     X       RHPBL(JPHOR,NLEV),    UPBL(JPHOR,NLEV),
     X        VPBL(JPHOR,NLEV),    PETA(JPHOR,NLEV),
     X       PUETA(JPHOR,NLEV),   PVETA(JPHOR,NLEV),
     X         PEH(JPHOR,NLEV+1),  PEHL(JPHOR,NLEV+1),
     X          RH(JPHOR,NLEV),      FI(JPHOR,NLEV+1),
     X        JBLTXX(JPHOR),STAT=IERR)
C
      IF ( IERR /= 0 ) THEN
         WRITE(6,*)'Could not allocate workspace in etaeta'
         CALL ABORT
      ENDIF
#endif
C***********************************************************************
C***********************************************************************
C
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


C     0.2    PRESET ALL OUTPUT FIELDS TO 'MISSING DATA'.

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
C
C
C***********************************************************************
C*     1.    PREPARATIONS
C
C-----------------------------------------------------------------------
C
C*     1.1   COMPUTE LARGE SCALE FULL ETA VALUES,
C*           FIND INDECES TO PLANETARY BOUNDARY LAYER TOP AND
C*           HIGHEST POSSIBLE LEVEL OF SMALL SCALE OROGRAPHY
C
       DO JLEV=1,NLEVEC
          ETAEC(JLEV) =AFEC(JLEV)/REFPRE + BFEC(JLEV)
       ENDDO
C
       DO JLEV=NLEVEC,1,-1
          IF( ETAEC(JLEV).GE.ETAPBL ) JBLTEC = JLEV
          IF( ETAEC(JLEV).GE.ETAPSC ) JPSCEC = JLEV
       ENDDO
C
C-----------------------------------------------------------------------
C*     1.2   FIND A:S AND B:S OF LARGE SCALE ETA HALF LEVELS
C
       AHEC(NLEVEC+1) = 0._jprb
       BHEC(NLEVEC+1) = 1._jprb
       DO JLEV=NLEVEC,2,-1
          AHEC(JLEV)=2._jprb*AFEC(JLEV) - AHEC(JLEV+1)
          IF(AFEC(JLEV).LT.AFEC(JLEV-1))THEN
             IF(AHEC(JLEV).GT.AFEC(JLEV-1).OR.AHEC(JLEV).LT.AFEC(JLEV))
     T            AHEC(JLEV)=0.5_jprb*(AFEC(JLEV-1)+AFEC(JLEV))
          ELSE
             IF(AHEC(JLEV).LT.AFEC(JLEV-1).OR.AHEC(JLEV).GT.AFEC(JLEV))
     T            AHEC(JLEV)=0.5_jprb*(AFEC(JLEV-1)+AFEC(JLEV))
          ENDIF
          BHEC(JLEV)=2._jprb*BFEC(JLEV) - BHEC(JLEV+1)
          IF(BFEC(JLEV).LT.BFEC(JLEV-1))THEN
             IF(BHEC(JLEV).GT.BFEC(JLEV-1).OR.BHEC(JLEV).LT.BFEC(JLEV))
     T            BHEC(JLEV)=0.5_jprb*(BFEC(JLEV-1)+BFEC(JLEV))
          ELSE
             IF(BHEC(JLEV).LT.BFEC(JLEV-1).OR.BHEC(JLEV).GT.BFEC(JLEV))
     T            BHEC(JLEV)=0.5_jprb*(BFEC(JLEV-1)+BFEC(JLEV))
          ENDIF
       ENDDO
       AHEC(1)        = 0._jprb
       BHEC(1)        = 0._jprb

C
C-----------------------------------------------------------------------
C*     1.2   FIND ETA FULL VALUES OF SMALL SCALE FIELD AND
C*           INDEX TO PLANETARY BOUNDARY LAYER TOP
C
       DO JLEV=1,NLEV
          ETA(JLEV) =  AF(JLEV)/REFPRE + BF(JLEV)
       ENDDO
       DO JLEV=NLEV,1,-1
          IF( ETA(JLEV).GT.ETAPBL ) JBLT = JLEV
       ENDDO
C
C-----------------------------------------------------------------------
C*     1.2   FIND A:S AND B:S OF SMALL SCALE ETA HALF LEVELS
C
       AH(NLEV+1) = 0._jprb
       BH(NLEV+1) = 1._jprb
       DO JLEV=NLEV,1,-1
          AH(JLEV) = MAX(2._jprb*AF(JLEV) - AH(JLEV+1), 0.0_jprb)
          BH(JLEV) = MAX(2._jprb*BF(JLEV) - BH(JLEV+1), 0.0_jprb)
       ENDDO
C
C-----------------------------------------------------------------------
C
       IF( LPRINT ) THEN
          WRITE(LUNPRN,*)' ETAEC=',(ETAEC(JLEV),JLEV=1,NLEVEC)
          WRITE(LUNPRN,*)' JBLTEC=',JBLTEC,' JPSCEC=',JPSCEC
          WRITE(LUNPRN,*)' AHEC=',(AHEC(JLEV),JLEV=1,NLEVEC+1)
          WRITE(LUNPRN,*)' BHEC=',(BHEC(JLEV),JLEV=1,NLEVEC+1)
          WRITE(LUNPRN,*)' ETA=',(ETA(JLEV),JLEV=1,NLEV)
          WRITE(LUNPRN,*)' JBLT=',JBLT
       ENDIF
C
C-----------------------------------------------------------------------
C*     1.3   COMPUTE PRELIMINARY SURFACE PRESSURE OF SMALL
C*           SCALE T AND Q- POINTS
C
C-----------------------------------------------------------------------
C
C*           DO THE CALCULATIONS FOR JPHOR POINTS AT A TIME
C*           IN ORDER TO SAVE WORKSPACE and ease OpenMP work sharing
C
C***********************************************************************
C***********************************************************************
C
       NBLKS = (NHOR - 1)/JPHOR + 1
!$omp parallel do private(jblk,jstart,jstop,jsub,jlen,jlev,jhor,nend),
!$omp& private(lnpec,tvec,phec,fiec,ztvsec,ztvs,zps,zp,ztv)
       DO JBLK = 1, NBLKS
         JSTART = (JBLK-1)*JPHOR + 1
         NEND = MIN(JSTART+JPHOR-1,NHOR)
  132    CONTINUE
 1331    CONTINUE
         IF (JSTART .LT. NEND .AND. (PSEC(JSTART) .GE. ZMDI
     ,       .OR. UEC(JSTART, 1) .GE. ZMDI
     ,       .OR. VEC(JSTART, 1) .GE. ZMDI) ) THEN
            JSTART = JSTART + 1
            GOTO 1331
         ENDIF
         JSTOP = JSTART + 1
 1332    CONTINUE
         IF (JSTOP .LE. NEND .AND. JSTOP - JSTART .LT. JPHOR) THEN
            IF (PSEC(JSTOP) .LT. ZMDI .AND. UEC(JSTOP, 1) .LT. ZMDI
     ,          .AND. VEC(JSTOP, 1) .LT. ZMDI) THEN
               JSTOP = JSTOP + 1
               GOTO 1332
            ENDIF
         ENDIF
C
         JSTOP = JSTOP - 1
         JSUB  = JSTART - 1
         JLEN  = JSTOP - JSTART + 1
C
C-----------------------------------------------------------------------
C*          1.3.1 FIND LOGARITHS OF PRESSURE AND VIRTUAL
C*           TEMPERATURES NEEDED OR TEMPERATURE INTERPOLATION
C*                AND EXTRAPOLATION
C
         DO JLEV=1,NLEVEC
            DO JHOR=JSTART,JSTOP
C
               LNPEC(JHOR-JSUB,JLEV) = LOG( AFEC(JLEV) +
     X              BFEC(JLEV)*PSEC(JHOR) )
C
               TVEC(JHOR-JSUB,JLEV) = (1._jprb + EPSM1I*QEC(JHOR,JLEV))*
     X              TEC(JHOR,JLEV)
C
            ENDDO
         ENDDO
C
C-----------------------------------------------------------------------
C*          1.3.2 FIND PRESSURES NEEDED FOR GEOPOTENTIAL
C*                CALCULATION
C
         DO JLEV=2,NLEVEC+1
            DO JHOR=JSTART,JSTOP
               PHEC(JHOR-JSUB,JLEV) = AHEC(JLEV) + BHEC(JLEV)*PSEC(JHOR)
            ENDDO
         ENDDO
C
C-----------------------------------------------------------------------
C*          1.3.3 FIND GEOPOTENTIALS NEEDED FOR SURFACE PRESSURE
C*                CALCULATIONS
C
         DO JHOR=JSTART,JSTOP
            FIEC(JHOR-JSUB,NLEVEC+1) = FISEC(JHOR)
         ENDDO
C
         DO JLEV=NLEVEC,2,-1
            DO JHOR=JSTART,JSTOP
               FIEC(JHOR-JSUB,JLEV) = FIEC(JHOR-JSUB,JLEV+1) +
     X              RAIR*TVEC(JHOR-JSUB,JLEV)*
     X              LOG( PHEC(JHOR-JSUB,JLEV+1)/
     X              PHEC(JHOR-JSUB,JLEV))
            ENDDO
         ENDDO
C
C-----------------------------------------------------------------------
      do jhor=jstart,jstop
        if( fis(jhor).le.fisec(jhor) ) then
          ztvsec = tvec(jhor-jsub,nlevec) +
     x  ( log(psec(jhor)) - lnpec(jhor-jsub,nlevec) )/
     x  ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*
     x  ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ztvs   =  ztvsec +
     x      ( fisec(jhor) - fis(jhor) )/gravit*0.0065_jprb
          ps(jhor) = psec(jhor)*
     x                 exp(  ( fisec(jhor) - fis(jhor) )/
     x                      (  RAIR*0.5_jprb*(ztvsec+ztvs)  )      )
        end if
      end do
c
      do jhor= jstart,jstop
        if( fis(jhor).le.fiec(jhor-jsub,nlevec) .and.
     x      fis(jhor).gt.fiec(jhor-jsub,nlevec+1)     ) then
          zps = phec(jhor-jsub,nlevec+1)*
     x          exp( ( - fis(jhor) + fiec(jhor-jsub,nlevec+1) )/
     x                    (RAIR*tvec(jhor-jsub,nlevec))  )
          zp = 0.5_jprb*( zps + phec(jhor-jsub,nlevec+1) )
          ztv = tvec(jhor-jsub,nlevec) +
     x        ( log(zp) - lnpec(jhor-jsub,nlevec) )/
     x        ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*
     x          ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ps(jhor) =
     x           phec(jhor-jsub,nlevec+1)*
     x           exp( ( - fis(jhor) + fiec(jhor-jsub,nlevec+1) )/
     x                 (RAIR*ztv)  )
        end if
      end do
c
      do jlev=nlevec-1,max(jpscec-1_jpim,1_jpim),-1
        do jhor= jstart,jstop
          if( fis(jhor).le.fiec(jhor-jsub,jlev) .and.
     x        fis(jhor).gt.fiec(jhor-jsub,jlev+1)     ) then
            zps = phec(jhor-jsub,jlev+1)*
     x            exp( ( - fis(jhor) + fiec(jhor-jsub,jlev+1) )/
     x                       (RAIR*tvec(jhor-jsub,jlev))  )
            zp = 0.5_jprb*( zps + phec(jhor-jsub,jlev+1) )
            ztv = tvec(jhor-jsub,jlev) +
     x          ( log(zp) - lnpec(jhor-jsub,jlev) )/
     x          ( lnpec(jhor-jsub,jlev+1) - lnpec(jhor-jsub,jlev) )*
     x            ( tvec(jhor-jsub,jlev+1) - tvec(jhor-jsub,jlev) )
            ps(jhor) =
     x             phec(jhor-jsub,jlev+1)*
     x             exp( ( - fis(jhor) + fiec(jhor-jsub,jlev+1) )/
     x                   (RAIR*ztv)  )
          end if
        end do
      end do
C
C-----------------------------------------------------------------------
C*          1.3.6 FIND 500 HPA GEOPOTENTIALS
C
      IF( LPSMOD ) THEN
         DO JLEV=NLEVEC,2,-1
            DO JHOR=JSTART,JSTOP
               IF( PHEC(JHOR-JSUB,JLEV) .LT. 50000._jprb .AND.
     X             PHEC(JHOR-JSUB,JLEV+1) .GE. 50000._jprb ) THEN
                  FI500(JHOR) =
     X                 ( LOG(PHEC(JHOR-JSUB,JLEV+1)/50000._jprb)*
     X                 FIEC(JHOR-JSUB,JLEV) +
     X                 LOG(50000._jprb/PHEC(JHOR-JSUB,JLEV))*
     X                 FIEC(JHOR-JSUB,JLEV+1) )/
     X                 LOG(PHEC(JHOR-JSUB,JLEV+1)/PHEC(JHOR-JSUB,JLEV))
               ENDIF
            ENDDO
         ENDDO
      ENDIF
C
C-----------------------------------------------------------------------
C
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                 JHORP.LE.JSTOP    ) THEN
         WRITE(LUNPRN,*)' LNPEC=',
     X       (LNPEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' TVEC=',
     X       (TVEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PHEC=',
     X       (PHEC(JHORP-JSUB,JLEV),JLEV=2,NLEVEC+1)
         WRITE(LUNPRN,*)' FIEC=',
     X       (FIEC(JHORP-JSUB,JLEV),JLEV=2,NLEVEC+1)
      ENDIF
C
C-----------------------------------------------------------------------
C
      IF( JSTOP.LT.NEND ) THEN
         JSTART = JSTOP + 1
         GOTO 132
      ENDIF
! end of this JBLK
      ENDDO
!$omp end parallel do
C
C***********************************************************************
C***********************************************************************
C
      DO JHOR=1,NHOR
         PSPREL(JHOR) = PS(JHOR)
      ENDDO
C
C-----------------------------------------------------------------------
C
      IF( LPRINT ) THEN
         WRITE(LUNPRN,*)' PSLAM=',PS(JHORP)
         WRITE(LUNPRN,*)' FI500EC=',FI500(JHORP)
      ENDIF
C
C***********************************************************************
C***********************************************************************
C*      DO THE REST OF THE CALCULATIONS FOR JPHOR POINTS AT A TIME
C*      IN ORDER TO SAVE WORKSPACE and ease OpenMP work sharing
C
!$omp parallel do private(jblk,jstart,jstop,jsub,jlen,jlev,jhor,nend),
!$omp& private(jx,jy,jbltxx,jsblt,jl1,jlevec,jsca,jbltx),
!$omp& private(psu,psv,psuec,psvec,dteta,dfi,pec,puec,pvec,ptec,rhec),
!$omp& private(ptpbl,scapbl,rhpbl,upbl,vpbl,peta,pueta,pveta,peh,pehl),
!$omp& private(rh,fi,qsat,w1,w2,ztv)
       DO JBLK = 1, NBLKS
         JSTART = (JBLK-1)*JPHOR + 1
         NEND = MIN(JSTART+JPHOR-1,NHOR)
 199     CONTINUE
 1991    CONTINUE
         IF (JSTART .LT. NEND .AND. (PSEC(JSTART) .GE. ZMDI
     ,        .OR. UEC(JSTART, 1) .GE. ZMDI
     ,        .OR. VEC(JSTART, 1) .GE. ZMDI) ) THEN
            JSTART = JSTART + 1
            GOTO 1991
         ENDIF
         JSTOP = JSTART + 1
 1992    CONTINUE
         IF (JSTOP .LE. NEND .AND. JSTOP - JSTART .LT. JPHOR) THEN
            IF (PSEC(JSTOP) .LT. ZMDI .AND. UEC(JSTOP, 1) .LT. ZMDI
     ,           .AND. VEC(JSTOP, 1) .LT. ZMDI) THEN
               JSTOP = JSTOP + 1
               GOTO 1992
            ENDIF
         ENDIF
C
         JSTOP = JSTOP - 1
         JSUB  = JSTART - 1
         JLEN  = JSTOP - JSTART + 1
C
C-----------------------------------------------------------------------
C*      2. SURFACE PRESSURE VALUES ARE INTERPOLATED TO THE STAGGERED
C*       U- AND V- GRIDPOINTS (IN CASE OF C-GRID)
C
         IF( ARAKAWA.EQ.'a' .OR. ARAKAWA.EQ.'A' ) THEN
c
            DO JHOR=JSTART,JSTOP
               PSUEC(JHOR-JSUB) = PSEC(JHOR)
               PSVEC(JHOR-JSUB) = PSEC(JHOR)
               PSU(JHOR-JSUB) = PS(JHOR)
               PSV(JHOR-JSUB) = PS(JHOR)
            ENDDO
C
         ELSE IF( ARAKAWA.EQ.'c' .OR. ARAKAWA.EQ.'C' ) THEN
C
            DO JHOR=JSTART,JSTOP
C
               JY = (JHOR-1)/NLON + 1
               JX = JHOR - (JY-1)*NLON
C
               IF( JX.EQ.NLON ) THEN
                  PSU(JHOR-JSUB) =PS(JHOR)
                  PSUEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE IF (PSEC(JHOR+1) .GE. ZMDI) THEN
                  PSU(JHOR-JSUB) =PS(JHOR)
                  PSUEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE
                  PSU(JHOR-JSUB) = 0.5_jprb*(PS(JHOR)
     X                 + PS(JHOR+1) )
                  PSUEC(JHOR-JSUB) = 0.5_jprb*( PSEC(JHOR)
     X                 + PSEC(JHOR+1) )
               ENDIF
C
               IF( JY.EQ.NLAT ) THEN
                  PSV(JHOR-JSUB) =PS(JHOR)
                  PSVEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE IF (PSEC(JHOR+NLON) .GE. ZMDI) THEN
                  PSV(JHOR-JSUB) =PS(JHOR)
                  PSVEC(JHOR-JSUB) = PSEC(JHOR)
               ELSE
                  PSV(JHOR-JSUB) = 0.5_jprb*(PS(JHOR)
     X                 + PS(JHOR+NLON) )
                  PSVEC(JHOR-JSUB) = 0.5_jprb*( PSEC(JHOR)
     X                 + PSEC(JHOR+NLON) )
               ENDIF
C
            ENDDO
C
         ELSE
C
            WRITE(6,*)' ARAKAWA ',ARAKAWA,'-GRID NOT DEFINED IN ETAETA!'
            CALL ABORT
C
         ENDIF
C
C***********************************************************************
C*     3. COMPUTE INPUT PRESSURES, POTENTIAL TEMPERATURES AND
C*          RELATIVE HUMIDITIES
C
      DO JLEV=1,NLEVEC
         DO JHOR=JSTART,JSTOP
            PEC(JHOR-JSUB,JLEV)  = AFEC(JLEV) +
     X           BFEC(JLEV)*PSEC(JHOR)
            PUEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +
     X           BFEC(JLEV)*PSUEC(JHOR-JSUB)
            PVEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +
     X           BFEC(JLEV)*PSVEC(JHOR-JSUB)
            PTEC(JHOR-JSUB,JLEV) = TEC(JHOR,JLEV)*
     X           (REFPRE/PEC(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
            RHEC(JHOR-JSUB,JLEV)=1.0E-05_jprb
            QSAT = EPSILO*ESATW(MAX(TEC(JHOR,JLEV),100.0_jprb))/
     X           PEC(JHOR-JSUB,JLEV)
            IF (QSAT .GT. 1.0E-05_jprb) RHEC(JHOR-JSUB,JLEV)=
     X        MAX(MIN(QEC(JHOR,JLEV)/QSAT,1._jprb),RHEC(JHOR-JSUB,JLEV))
         ENDDO
      ENDDO
C
C***********************************************************************
C*   4.0 TEST PRINT OF INPUT FIELDS
C
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                 JHORP.LE.JSTOP    ) THEN
         WRITE(LUNPRN,*)' TEC=',
     X         (TEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' UEC=',
     X         (UEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' VEC=',
     X         (VEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' QEC=',
     X         (QEC(JHORP,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PEC=',
     X         (PEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PUEC=',
     X         (PUEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PVEC=',
     X         (PVEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' PTEC=',
     X         (PTEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
         WRITE(LUNPRN,*)' RHEC=',
     X         (RHEC(JHORP-JSUB,JLEV),JLEV=1,NLEVEC)
      ENDIF
C
C***********************************************************************
C*       5. INTERPOLATE IN BOUNDARY LAYER WITH ETA
C*          AS VERTICAL COORDINATE
C
      JSBLT = MAX(1_JPIM,JBLT-NOVBLT)
      DO JLEV=JSBLT,NLEV
C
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
               IF( ETA(JLEV).GE.ETAEC(JLEVEC) .AND.
     X              ETA(JLEV).LT.ETAEC(JLEVEC+1) ) THEN
                  JL1 = JLEVEC
                  W2 = LOG(       ETA(JLEV)/ETAEC(JLEVEC) )/
     X                 LOG( ETAEC(JLEVEC+1)/ETAEC(JLEVEC) )
                  W1 = 1._jprb - W2
               ENDIF
            ENDDO
         ENDIF
C
         DO JHOR=JSTART,JSTOP
            PTPBL(JHOR-JSUB,JLEV) = W1*PTEC(JHOR-JSUB,JL1) +
     X           W2*PTEC(JHOR-JSUB,JL1+1)
            RHPBL(JHOR-JSUB,JLEV) = W1*RHEC(JHOR-JSUB,JL1) +
     X           W2*RHEC(JHOR-JSUB,JL1+1)
c
            DO JSCA = 1,NSCA
               SCAPBL(JHOR-JSUB,JLEV,JSCA)= 
     X              W1*SCAEC(JHOR,JL1  ,JSCA) +
     X              W2*SCAEC(JHOR,JL1+1,JSCA)
            ENDDO
c
            UPBL(JHOR-JSUB,JLEV)  = W1*UEC(JHOR,JL1) +
     X           W2*UEC(JHOR,JL1+1)
            VPBL(JHOR-JSUB,JLEV)  = W1*VEC(JHOR,JL1) +
     X           W2*VEC(JHOR,JL1+1)
         ENDDO
C
      ENDDO
C
C
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                 JHORP.LE.JSTOP         ) THEN
C
         WRITE(LUNPRN,*)'  PT=',
     X         (PTPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  RH=',
     X         (RHPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  U=',
     X         (UPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
         WRITE(LUNPRN,*)'  V=',
     X         (VPBL(JHORP-JSUB,JLEV),JLEV=JSBLT,NLEV)
C
      ENDIF
C
C***********************************************************************
C*       6. COMPUTE PRESSURES FOR SMALL-SCALE FIELDS AND
C*          INTERPOLATE IN FREE ATMOSPHERE WITH PRESSURE
C*          AS VERTICAL COORDINATE
C
      DO JLEV=1,NLEV
         DO JHOR=JSTART,JSTOP
            PETA(JHOR-JSUB,JLEV)   = AF(JLEV) + BF(JLEV)*PS(JHOR)
            PUETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSU(JHOR-JSUB)
            PVETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSV(JHOR-JSUB)
            PEH(JHOR-JSUB,JLEV+1)  = AH(JLEV+1) + BH(JLEV+1)*PS(JHOR)
            PEHL(JHOR-JSUB,JLEV+1) =  LOG( PEH(JHOR-JSUB,JLEV+1) )
         ENDDO
      ENDDO
C
      DO JLEV=1,JBLT
C
         DO JSCA = 1, NSCA
C
            IF ( INTPM(JSCA) /= 0 ) CYCLE
C
            CALL VINT(JSTART,JSTOP,NLEVEC,SCAEC(:,:,JSCA),KDIM1,   0,
     X                                 PEC,        JPHOR,    JSUB,
     X                         SCA(1,JLEV,JSCA),KDIM1,       0,
     X                        PETA(1,JLEV),        JPHOR,    JSUB)
C
         ENDDO
C
         CALL VINT(JSTART,JSTOP,NLEVEC,UEC,KDIM1,      0,
     X                                PUEC,        JPHOR,    JSUB,
     X                           U(1,JLEV),KDIM1,      0,
     X                       PUETA(1,JLEV),        JPHOR,    JSUB)
C
         CALL VINT(JSTART,JSTOP,NLEVEC,VEC,KDIM1,      0,
     X                                PVEC,        JPHOR,    JSUB,
     X                           V(1,JLEV),KDIM1,      0,
     X                       PVETA(1,JLEV),        JPHOR,    JSUB)
C
      ENDDO
C
      call prep_vintgr(jlen,nlev,nlevec,
     x                  af,bf,afec,bfec,
     x                    ps(jstart:jstop),
     x                  psec(jstart:jstop))
C
      call vintgr(jlen,nlev,nlevec,
     x                     t(jstart:jstop,:),
     x                   tec(jstart:jstop,:))
c
      call vintgr(jlen,nlev,nlevec,
     x                    rh(1:jlen,:),
     x                  rhec(1:jlen,:))
c
      DO JSCA = 1, NSCA

         SELECT CASE( INTPM(JSCA))
         CASE(-1)
c        Set constant
         sca(jstart:jstop,:,jsca) = 0._jprb
         CASE( 0)
c        This case is done abowe
         CASE( 1)
c        Integrate
         call vintgr(jlen,nlev,nlevec,
     x                 sca(jstart:jstop,:,jsca),
     x               scaec(jstart:jstop,:,jsca))

         CASE DEFAULT
            WRITE(6,*)'No such interpolation method implememented'
            CALL ABORT
         END SELECT
c
      ENDDO
c
      call clear_vintgr
C
C
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                 JHORP.LE.JSTOP         ) THEN
C
         WRITE(6,*)' PETA=',
     X        (PETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PUETA=',
     X        (PUETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PVETA=',
     X        (PVETA(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(6,*)' PEH=',
     X        (PEH(JHORP-JSUB,JLEV),JLEV=2,NLEV+1)
         WRITE(6,*)' PEHL=',
     X        (PEHL(JHORP-JSUB,JLEV),JLEV=2,NLEV+1)
         WRITE(6,*)' T=',
     X        (T(JHORP,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' RH=',
     X        (RH(JHORP-JSUB,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' U=',
     X        (U(JHORP,JLEV),JLEV=1,JBLT)
         WRITE(6,*)' V=',
     X        (V(JHORP,JLEV),JLEV=1,JBLT)
C
      ENDIF
C
C***********************************************************************
C*       7. COMPUTE BOUNDARY LAYER TEMPERATURE CORRECTION FACTOR
C*          AND MERGE BOUNDARY LAYER AND FREE ATMOSPHERE
C*          PROFILES
C
      DO JHOR=JSTART,JSTOP
         JBLTXX(JHOR-JSUB) = JBLT
      ENDDO
C
      DO JLEV=JBLT-1,JSBLT,-1
         DO JHOR=JSTART,JSTOP
            IF( PETA(JHOR-JSUB,JLEV).GT.PEC(JHOR-JSUB,JBLTEC) )
     X           JBLTXX(JHOR-JSUB) = JLEV
         ENDDO
      ENDDO
C
      DO JHOR=JSTART,JSTOP
         JBLTX = JBLTXX(JHOR-JSUB)
         DTETA(JHOR-JSUB) = T(JHOR,JBLTX)*
     X        (REFPRE/PETA(JHOR-JSUB,JBLTX))**(RAIR/CPAIR)
     X        - PTPBL(JHOR-JSUB,JBLTX)
      ENDDO
C
      DO JLEV=JSBLT,NLEV
         DO JHOR=JSTART,JSTOP
            IF( JLEV.GE.JBLTXX(JHOR-JSUB)  )THEN
               T(JHOR,JLEV) = (PTPBL(JHOR-JSUB,JLEV)+DTETA(JHOR-JSUB))/
     X              (REFPRE/PETA(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
               RH(JHOR-JSUB,JLEV) = RHPBL(JHOR-JSUB,JLEV)

               DO JSCA=1,NSCA
                  SCA(JHOR,JLEV,JSCA) = SCAPBL(JHOR-JSUB,JLEV,JSCA)
               ENDDO

               U(JHOR,JLEV) = UPBL(JHOR-JSUB,JLEV)
               V(JHOR,JLEV) = VPBL(JHOR-JSUB,JLEV)
            ENDIF
         ENDDO
      ENDDO
C
      IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                 JHORP.LE.JSTOP      ) THEN
         WRITE(LUNPRN,*)' DTETA=',DTETA(JHORP-JSUB)
         WRITE(LUNPRN,*)' T=',
     X        (T(JHORP,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' RH=',
     X        (RH(JHORP-JSUB,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' U=',
     X        (U(JHORP,JLEV),JLEV=1,NLEV)
         WRITE(LUNPRN,*)' V=',
     X        (V(JHORP,JLEV),JLEV=1,NLEV)
      ENDIF
C
C***********************************************************************
C*       8. COMPUTE 500 HPA GEOPOTENTIAL FROM INTERPOLATED PROFILE,
C*          COMPARE WITH LARGE SCALE 500 HPA GEOPOTENTIAL AND
C*          CORRECT SURFACE PRESSURE SO THAT LARGE SCALE  AND
C*          SMALL SCALE GEOPOTENTIALS AGREE
C
      IF( LPSMOD ) THEN
C
         DO JHOR=JSTART,JSTOP
            FI(JHOR-JSUB,NLEV+1) = FIS(JHOR)
         ENDDO
C
         DO JLEV=NLEV,2,-1
            DO JHOR=JSTART,JSTOP
               QSAT = EPSILO*ESATW(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
               Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
               FI(JHOR-JSUB,JLEV) = FI(JHOR-JSUB,JLEV+1) +
     X              RAIR*(1._jprb+EPSM1I*Q(JHOR,JLEV))*T(JHOR,JLEV)*
     X              ( PEHL(JHOR-JSUB,JLEV+1) - PEHL(JHOR-JSUB,JLEV) )
            ENDDO
         ENDDO
C
         DO JLEV=NLEV,2,-1
            DO JHOR=JSTART,JSTOP
               IF( PEH(JHOR-JSUB,JLEV) .LT. 50000._jprb .AND.
     X              PEH(JHOR-JSUB,JLEV+1) .GE. 50000._jprb ) THEN
                  DFI(JHOR-JSUB) = FI500(JHOR) -
     X                 (LOG(PEH(JHOR-JSUB,JLEV+1)/50000._jprb)*
     X                 FI(JHOR-JSUB,JLEV) +
     X                 LOG(50000._jprb/PEH(JHOR-JSUB,JLEV))*
     X                 FI(JHOR-JSUB,JLEV+1) )/
     X                 LOG(PEH(JHOR-JSUB,JLEV+1)/PEH(JHOR-JSUB,JLEV))
               ENDIF
            ENDDO
         ENDDO
C
         DO JHOR=JSTART,JSTOP
            ZTV=(1._jprb+EPSM1I*Q(JHOR,NLEV))*T(JHOR,NLEV)
            PS(JHOR) = PS(JHOR)*
     X           EXP( DFI(JHOR-JSUB)/(RAIR*ZTV) )
         ENDDO
C
         IF( LPRINT .AND. JHORP.GE.JSTART .AND.
     X                    JHORP.LE.JSTOP         ) THEN
            WRITE(LUNPRN,*)' Q=',
     X             (Q(JHORP,JLEV),JLEV=1,NLEV)
            WRITE(LUNPRN,*)' FI=',
     X             (FI(JHORP-JSUB,JLEV),JLEV=1,NLEV+1)
            WRITE(LUNPRN,*)' DFI=',DFI(JHORP-JSUB)
            WRITE(LUNPRN,*)' PS=',PS(JHORP)
         ENDIF
C
      ENDIF
C-----------------------------------------------------------------
C*       9. COMPUTE CORRECTED PRESSURES AND
C*          CONVERT RELATIVE HUMIDITIES TO SPECIFIC HUMIDITIES
C
      DO JLEV=1,NLEV
         DO JHOR=JSTART,JSTOP
            PETA(JHOR-JSUB,JLEV) =  AF(JLEV) + BF(JLEV)*PS(JHOR)
            QSAT = EPSILO*ESATW(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
            Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
         ENDDO
      ENDDO
C
C----------------------------------------------------------------------
C
      IF( JSTOP.LT.NEND ) THEN
         JSTART = JSTOP + 1
         GOTO 199
      ENDIF
!end of this JBLK
      ENDDO
!$omp end parallel do
C
C***********************************************************************
C***********************************************************************
C
#ifdef OPENMP_WORKS_WITH_ALLOCATABLE_ARRAYS
      DEALLOCATE(
     X     ETAEC,   AHEC,   BHEC,
     X       ETA,       AH,       BH,
     X       PSU,    PSV,
     X     PSUEC,  PSVEC,    DTETA,
     X       DFI,
     X       LNPEC,    TVEC,
     X         PEC,    PUEC,
     X        PVEC,    PTEC,
     X        RHEC,    PHEC,
     X        FIEC, PTPBL,
     X       SCAPBL,
     X       RHPBL,    UPBL,
     X        VPBL,    PETA,
     X       PUETA,   PVETA,
     X         PEH,  PEHL,
     X          RH,      FI,
     X        JBLTXX)
#endif

      RETURN
C
      END
