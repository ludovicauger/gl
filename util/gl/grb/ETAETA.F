c Library:prpo $RCSfile: ETAETA.f,v $, $Revision: 1.6 $
c checked in by $Author: LauraRontu $ at $Date: 2004/04/13 07:07:52 $
c $State: Exp $, $Locker:  $
c $Log: ETAETA.f,v $
c Revision 1.6  2004/04/13 07:07:52  LauraRontu
c (HIRLAM version 6.2.5)
c Safety limits on saturation pressure
c
c Revision 1.5  2003/06/23 07:05:45  LauraRontu
c (HIRLAM version 6.1.2)
c interpolation of boundary tke and cloud water,correction of JPLEVEC
c
c Revision 1.4  1999/10/25 08:10:08  NGustafsson
c Simplified preliminary surface pressure calculation
c
c Revision 1.3  1999/04/22 10:31:48  GerardCats
c Modify loop 110 to allow arbitrary distribution of input levels
c
c Revision 1.2  1997/04/07 10:23:39  GerardCats
c Remove Convex options: Now in makefile.CONVEX
c
c Revision 1.1  1996/09/06 14:10:18  GCats
c Created from prpo.apl, HIRLAM version 2.6.0, by Gerard Cats
c
C<A NAME="header">
      SUBROUTINE ETAETA(LONDIM,LATDIM,NLON,NLAT,NSCA,
     X                  ARAKAWA,REFPRE,LPSMOD,
     X                  NLEVEC,AFEC,BFEC,FISEC,PSEC,TEC,UEC,VEC,QEC,
     X                  SCAEC,
     X                  NLEV,  AF,  BF,  FIS,  PS,  T,  U,  V,  Q,
     X                  SCA,
     X                  PSPREL,FI500,LPRINT,IPRINT,JPRINT,LUNPRN)
C
      USE constants, ONLY : gravit,rair,cpair,epsilo

      IMPLICIT NONE
C
      INTEGER LONDIM,LATDIM,NLON,NLAT,NSCA
      CHARACTER*1 ARAKAWA
      REAL REFPRE
      LOGICAL LPSMOD
      INTEGER NLEVEC
      REAL    AFEC(NLEVEC),BFEC(NLEVEC),
     X         FISEC(LONDIM*LATDIM),
     X          PSEC(LONDIM*LATDIM),
     X           TEC(LONDIM*LATDIM,NLEVEC),
     X           UEC(LONDIM*LATDIM,NLEVEC),
     X           VEC(LONDIM*LATDIM,NLEVEC),
     X           QEC(LONDIM*LATDIM,NLEVEC),
     X          SCAEC(LONDIM*LATDIM,NLEVEC,NSCA)
      INTEGER NLEV
      REAL    AF(NLEV),BF(NLEV),
     X         FIS(LONDIM*LATDIM),
     X          PS(LONDIM*LATDIM),
     X           T(LONDIM*LATDIM,NLEV),
     X           U(LONDIM*LATDIM,NLEV),
     X           V(LONDIM*LATDIM,NLEV),
     X           Q(LONDIM*LATDIM,NLEV),
     X         SCA(LONDIM*LATDIM,NLEV,NSCA),
     X      PSPREL(LONDIM*LATDIM),
     X       FI500(LONDIM*LATDIM)
      LOGICAL LPRINT
      INTEGER IPRINT,JPRINT,LUNPRN
C
C-----------------------------------------------------------------------
C
C*  WORK SPACE

C
      INTEGER JPHOR,JSCA
      PARAMETER (JPHOR=2500)
C
      REAL, ALLOCATABLE ::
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
C
      INTEGER,ALLOCATABLE :: JBLTXX(:)
C
C<A NAME="n10">
C     USE DOUBLE PRECISION IN CASE OF 32 BITS ONLY
C
      DOUBLE PRECISION ZSUMP,ZSUMT,ZSUMPP,ZSUMTP,ZB,ZC,ZLPSLS
C
      INTEGER JLEV,JBLTEC,JPSCEC,JBLT,NHOR,JHOR,JHORP,JX,JY,
     X        JL1,NOVBLT,JSBLT,JBLTX,JLEVEC,JSTART,JSTOP,JSUB,
     X        IERR
      REAL QSAT,ETAPBL,ETAPSC,EPSM1I,W1,W2,ZTV
      REAL    ZMDI

      real ztvsec,ztvs,zps,zp


C
C-----------------------------------------------------------------------
C*    STATURATION VAPOUR PRESSURE TABLES AND FUNCTIONS
C
#include "ESCOM.inc"
#include "ESAT.inc"
C
C
C***********************************************************************
C***********************************************************************
C*    ALLOCATE WORK SPACE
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
C***********************************************************************
C***********************************************************************
C
      ZMDI = -99.
      JHORP = (JPRINT-1)*NLON + IPRINT
      EPSM1I = 1./EPSILO - 1.
      ETAPBL = 0.80
      NOVBLT = 3
      ETAPSC = 0.5 ! only look for layers to calculate HIRLAM ps if
                   ! eta-ecmwf.ge.etapsc
      NHOR = NLON*NLAT

C<A NAME="s0.1">

C<A NAME="s0.2">
C     0.2    PRESET ALL OUTPUT FIELDS TO 'MISSING DATA'.

      IF (.FALSE.) THEN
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
      ENDIF
C
C
C***********************************************************************
C<A NAME="s1.">
C*     1.    PREPARATIONS
C
C-----------------------------------------------------------------------
C
C*     1.1   COMPUTE LARGE SCALE FULL ETA VALUES,
C*           FIND INDECES TO PLANETARY BOUNDARY LAYER TOP AND
C*           HIGHEST POSSIBLE LEVEL OF SMALL SCALE OROGRAPHY
C
       DO 105 JLEV=1,NLEVEC
  105  ETAEC(JLEV) =AFEC(JLEV)/REFPRE + BFEC(JLEV)
C
       DO 108 JLEV=NLEVEC,1,-1
       IF( ETAEC(JLEV).GE.ETAPBL ) JBLTEC = JLEV
       IF( ETAEC(JLEV).GE.ETAPSC ) JPSCEC = JLEV
  108  CONTINUE
C
C-----------------------------------------------------------------------
C<A NAME="FullAB">
C*     1.2   FIND A:S AND B:S OF LARGE SCALE ETA HALF LEVELS
C
       AHEC(NLEVEC+1) = 0.
       BHEC(NLEVEC+1) = 1.
       DO 110 JLEV=NLEVEC,2,-1
       AHEC(JLEV)=2.*AFEC(JLEV) - AHEC(JLEV+1)
       IF(AFEC(JLEV).LT.AFEC(JLEV-1))THEN
         IF(AHEC(JLEV).GT.AFEC(JLEV-1).OR.AHEC(JLEV).LT.AFEC(JLEV))
     T      AHEC(JLEV)=0.5*(AFEC(JLEV-1)+AFEC(JLEV))
       ELSE
         IF(AHEC(JLEV).LT.AFEC(JLEV-1).OR.AHEC(JLEV).GT.AFEC(JLEV))
     T      AHEC(JLEV)=0.5*(AFEC(JLEV-1)+AFEC(JLEV))
       ENDIF
       BHEC(JLEV)=2.*BFEC(JLEV) - BHEC(JLEV+1)
       IF(BFEC(JLEV).LT.BFEC(JLEV-1))THEN
         IF(BHEC(JLEV).GT.BFEC(JLEV-1).OR.BHEC(JLEV).LT.BFEC(JLEV))
     T      BHEC(JLEV)=0.5*(BFEC(JLEV-1)+BFEC(JLEV))
       ELSE
         IF(BHEC(JLEV).LT.BFEC(JLEV-1).OR.BHEC(JLEV).GT.BFEC(JLEV))
     T      BHEC(JLEV)=0.5*(BFEC(JLEV-1)+BFEC(JLEV))
       ENDIF
  110  CONTINUE
       AHEC(1)        = 0.
       BHEC(1)        = 0.

C
C-----------------------------------------------------------------------
C<A NAME="s1.2">
C*     1.2   FIND ETA FULL VALUES OF SMALL SCALE FIELD AND
C*           INDEX TO PLANETARY BOUNDARY LAYER TOP
C
       DO 115 JLEV=1,NLEV
  115  ETA(JLEV) =  AF(JLEV)/REFPRE + BF(JLEV)
       DO 120 JLEV=NLEV,1,-1
       IF( ETA(JLEV).GT.ETAPBL ) JBLT = JLEV
  120  CONTINUE
C
C-----------------------------------------------------------------------
C<A NAME="s1.2">
C*     1.2   FIND A:S AND B:S OF SMALL SCALE ETA HALF LEVELS
C
       AH(NLEV+1) = 0.
       BH(NLEV+1) = 1.
       DO 130 JLEV=NLEV,1,-1
      AH(JLEV) = MAX(2.*AF(JLEV) - AH(JLEV+1), 0.)
  130 BH(JLEV) = MAX(2.*BF(JLEV) - BH(JLEV+1), 0.)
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
C<A NAME="s1.3">
C*     1.3   COMPUTE PRELIMINARY SURFACE PRESSURE OF SMALL
C*           SCALE T AND Q- POINTS
C
C-----------------------------------------------------------------------
C
C*           DO THE CALCULATIONS FOR JPHOR POINTS AT A TIME
C*           IN ORDER TO SAVE WORKSPACE
C
C***********************************************************************
C***********************************************************************
C
         JSTART = 1
  132    CONTINUE
 1331    CONTINUE
         IF (JSTART .LT. NHOR .AND. (PSEC(JSTART) .EQ. ZMDI
     ,       .OR. UEC(JSTART, 1) .EQ. ZMDI
     ,       .OR. VEC(JSTART, 1) .EQ. ZMDI) ) THEN
            JSTART = JSTART + 1
            GOTO 1331
         ENDIF
         JSTOP = JSTART + 1
 1332    CONTINUE
         IF (JSTOP .LE. NHOR .AND. JSTOP - JSTART .LT. JPHOR) THEN
            IF (PSEC(JSTOP) .NE. ZMDI .AND. UEC(JSTOP, 1) .NE. ZMDI
     ,          .AND. VEC(JSTOP, 1) .NE. ZMDI) THEN
               JSTOP = JSTOP + 1
               GOTO 1332
            ENDIF
         ENDIF
         JSTOP = JSTOP - 1
         JSUB  = JSTART - 1
C
C-----------------------------------------------------------------------
C<A NAME="s1.3.1">
C*          1.3.1 FIND LOGARITHS OF PRESSURE AND VIRTUAL
C*           TEMPERATURES NEEDED OR TEMPERATURE INTERPOLATION
C*                AND EXTRAPOLATION
C
       DO 135 JLEV=1,NLEVEC
       DO 135 JHOR=JSTART,JSTOP
C
       LNPEC(JHOR-JSUB,JLEV) = LOG( AFEC(JLEV) +
     X                   BFEC(JLEV)*PSEC(JHOR) )
C
       TVEC(JHOR-JSUB,JLEV) = ( 1. + EPSM1I*QEC(JHOR,JLEV) )*
     X                   TEC(JHOR,JLEV)
C
  135  CONTINUE
C
C-----------------------------------------------------------------------
C<A NAME="s1.3.2">
C*          1.3.2 FIND PRESSURES NEEDED FOR GEOPOTENTIAL
C*                CALCULATION
C
       DO 140 JLEV=2,NLEVEC+1
       DO 140 JHOR=JSTART,JSTOP
  140  PHEC(JHOR-JSUB,JLEV) = AHEC(JLEV) + BHEC(JLEV)*PSEC(JHOR)
C
C-----------------------------------------------------------------------
C<A NAME="s1.3.3">
C*          1.3.3 FIND GEOPOTENTIALS NEEDED FOR SURFACE PRESSURE
C*                CALCULATIONS
C
       DO 150 JHOR=JSTART,JSTOP
  150  FIEC(JHOR-JSUB,NLEVEC+1) = FISEC(JHOR)
C
       DO 160 JLEV=NLEVEC,2,-1
       DO 160 JHOR=JSTART,JSTOP
  160  FIEC(JHOR-JSUB,JLEV) = FIEC(JHOR-JSUB,JLEV+1) +
     X          RAIR*TVEC(JHOR-JSUB,JLEV)*
     X          LOG( PHEC(JHOR-JSUB,JLEV+1)/
     X                PHEC(JHOR-JSUB,JLEV))
C
C-----------------------------------------------------------------------
C<A NAME="s1.3.4">
      do jhor=jstart,jstop
        if( fis(jhor).le.fisec(jhor) ) then
          ztvsec = tvec(jhor-jsub,nlevec) +
     x  ( log(psec(jhor)) - lnpec(jhor-jsub,nlevec) )/
     x  ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*
     x  ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ztvs   =  ztvsec +
     x      ( fisec(jhor) - fis(jhor) )/gravit*0.0065
          ps(jhor) = psec(jhor)*
     x                 exp(  ( fisec(jhor) - fis(jhor) )/
     x                      (  RAIR*0.5*(ztvsec+ztvs)  )      )
        end if
      end do
c
C<A NAME="s1.3.5">
      do jhor= jstart,jstop
        if( fis(jhor).le.fiec(jhor-jsub,nlevec) .and.
     x      fis(jhor).gt.fiec(jhor-jsub,nlevec+1)     ) then
          zps = phec(jhor-jsub,nlevec+1)*
     x          exp( ( fis(jhor) - fiec(jhor-jsub,nlevec+1) )/
     x                    (RAIR*tvec(jhor-jsub,nlevec))  )
          zp = 0.5*( zps + phec(jhor-jsub,nlevec+1) )
          ztv = tvec(jhor-jsub,nlevec) +
     x        ( log(zp) - lnpec(jhor-jsub,nlevec) )/
     x        ( lnpec(jhor-jsub,nlevec-1) - lnpec(jhor-jsub,nlevec) )*
     x          ( tvec(jhor-jsub,nlevec-1) - tvec(jhor-jsub,nlevec) )
          ps(jhor) =
     x           phec(jhor-jsub,nlevec+1)*
     x           exp( ( fis(jhor) - fiec(jhor-jsub,nlevec+1) )/
     x                 (RAIR*ztv)  )
        end if
      end do
c
      do jlev=nlevec-1,max(jpscec-1,1),-1
        do jhor= jstart,jstop
          if( fis(jhor).le.fiec(jhor-jsub,jlev) .and.
     x        fis(jhor).gt.fiec(jhor-jsub,jlev+1)     ) then
            zps = phec(jhor-jsub,jlev+1)*
     x            exp( ( fis(jhor) - fiec(jhor-jsub,jlev+1) )/
     x                       (RAIR*tvec(jhor-jsub,jlev))  )
            zp = 0.5*( zps + phec(jhor-jsub,jlev+1) )
            ztv = tvec(jhor-jsub,jlev) +
     x          ( log(zp) - lnpec(jhor-jsub,jlev) )/
     x          ( lnpec(jhor-jsub,jlev+1) - lnpec(jhor-jsub,jlev) )*
     x            ( tvec(jhor-jsub,jlev+1) - tvec(jhor-jsub,jlev) )
            ps(jhor) =
     x             phec(jhor-jsub,jlev+1)*
     x             exp( ( fis(jhor) - fiec(jhor-jsub,jlev+1) )/
     x                   (RAIR*ztv)  )
          end if
        end do
      end do
C
C-----------------------------------------------------------------------
C<A NAME="s1.3.6">
C*          1.3.6 FIND 500 HPA GEOPOTENTIALS
C
      IF( LPSMOD ) THEN
C
         DO 188 JLEV=NLEVEC,2,-1
C
         DO 185 JHOR=JSTART,JSTOP
C
         IF( PHEC(JHOR-JSUB,JLEV).LT.50000. .AND.
     X       PHEC(JHOR-JSUB,JLEV+1).GE.50000. ) THEN
C
            FI500(JHOR) =
     X         (  LOG(PHEC(JHOR-JSUB,JLEV+1)/50000.)*
     X                FIEC(JHOR-JSUB,JLEV) +
     X            LOG(50000./PHEC(JHOR-JSUB,JLEV))*
     X                FIEC(JHOR-JSUB,JLEV+1) )/
     X        LOG(PHEC(JHOR-JSUB,JLEV+1)/PHEC(JHOR-JSUB,JLEV))
C
         ENDIF
C
  185    CONTINUE
C
  188    CONTINUE
C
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
      IF( JSTOP.LT.NHOR ) THEN
         JSTART = JSTOP + 1
         GOTO 132
      ENDIF
C
C***********************************************************************
C***********************************************************************
C
      DO 190 JHOR=1,NHOR
      PSPREL(JHOR) = PS(JHOR)
  190 CONTINUE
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
C<A NAME="n30">
C*      DO THE REST OF THE CALCULATIONS FOR JPHOR POINTS AT A TIME
C*      IN ORDER TO SAVE WORKSPACE
C
      JSTART = 1
  199 CONTINUE
 1991 CONTINUE
      IF (JSTART .LT. NHOR .AND. (PSEC(JSTART) .EQ. ZMDI
     ,    .OR. UEC(JSTART, 1) .EQ. ZMDI
     ,    .OR. VEC(JSTART, 1) .EQ. ZMDI) ) THEN
         JSTART = JSTART + 1
         GOTO 1991
      ENDIF
      JSTOP = JSTART + 1
 1992 CONTINUE
      IF (JSTOP .LE. NHOR .AND. JSTOP - JSTART .LT. JPHOR) THEN
         IF (PSEC(JSTOP) .NE. ZMDI .AND. UEC(JSTOP, 1) .NE. ZMDI
     ,       .AND. VEC(JSTOP, 1) .NE. ZMDI) THEN
            JSTOP = JSTOP + 1
            GOTO 1992
         ENDIF
      ENDIF
      JSTOP = JSTOP - 1
      JSUB  = JSTART - 1
C
C-----------------------------------------------------------------------
C<A NAME="s2.">
C*      2. SURFACE PRESSURE VALUES ARE INTERPOLATED TO THE STAGGERED
C*       U- AND V- GRIDPOINTS (IN CASE OF C-GRID)
C
      IF( ARAKAWA.EQ.'a' .OR. ARAKAWA.EQ.'A' ) THEN
c
         DO 205 JHOR=JSTART,JSTOP
         PSUEC(JHOR-JSUB) = PSEC(JHOR)
         PSVEC(JHOR-JSUB) = PSEC(JHOR)
         PSU(JHOR-JSUB) = PS(JHOR)
         PSV(JHOR-JSUB) = PS(JHOR)
  205    CONTINUE
C
      ELSE IF( ARAKAWA.EQ.'c' .OR. ARAKAWA.EQ.'C' ) THEN
C
         DO 210 JHOR=JSTART,JSTOP
C
         JY = (JHOR-1)/NLON + 1
         JX = JHOR - (JY-1)*NLON
C
         IF( JX.EQ.NLON ) THEN
            PSU(JHOR-JSUB) =PS(JHOR)
            PSUEC(JHOR-JSUB) = PSEC(JHOR)
         ELSE IF (PSEC(JHOR+1) .EQ. ZMDI) THEN
            PSU(JHOR-JSUB) =PS(JHOR)
            PSUEC(JHOR-JSUB) = PSEC(JHOR)
         ELSE
            PSU(JHOR-JSUB) = 0.5*(PS(JHOR)
     X                         + PS(JHOR+1) )
            PSUEC(JHOR-JSUB) = 0.5*( PSEC(JHOR)
     X                         + PSEC(JHOR+1) )
         ENDIF
C
         IF( JY.EQ.NLAT ) THEN
            PSV(JHOR-JSUB) =PS(JHOR)
            PSVEC(JHOR-JSUB) = PSEC(JHOR)
         ELSE IF (PSEC(JHOR+NLON) .EQ. ZMDI) THEN
            PSV(JHOR-JSUB) =PS(JHOR)
            PSVEC(JHOR-JSUB) = PSEC(JHOR)
         ELSE
            PSV(JHOR-JSUB) = 0.5*(PS(JHOR)
     X                       + PS(JHOR+NLON) )
            PSVEC(JHOR-JSUB) = 0.5*( PSEC(JHOR)
     X                        + PSEC(JHOR+NLON) )
         ENDIF
C
  210    CONTINUE
C
      ELSE
C
         WRITE(6,*)' ARAKAWA ',ARAKAWA,'-GRID NOT DEFINED IN ETAETA!'
         CALL ABORT
C
      ENDIF
C
C***********************************************************************
C<A NAME="s3.">
C*     3. COMPUTE INPUT PRESSURES, POTENTIAL TEMPERATURES AND
C*          RELATIVE HUMIDITIES
C
      DO 310 JLEV=1,NLEVEC
      DO 310 JHOR=JSTART,JSTOP
      PEC(JHOR-JSUB,JLEV)  = AFEC(JLEV) +
     X                       BFEC(JLEV)*PSEC(JHOR)
      PUEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +
     X                       BFEC(JLEV)*PSUEC(JHOR-JSUB)
      PVEC(JHOR-JSUB,JLEV) = AFEC(JLEV) +
     X                       BFEC(JLEV)*PSVEC(JHOR-JSUB)
  310 CONTINUE
C
      DO 320 JLEV=1,NLEVEC
      DO 320 JHOR=JSTART,JSTOP
      PTEC(JHOR-JSUB,JLEV) = TEC(JHOR,JLEV)*
     X       (REFPRE/PEC(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
  320 CONTINUE
C
      DO 330 JLEV=1,NLEVEC
      DO 330 JHOR=JSTART,JSTOP
      RHEC(JHOR-JSUB,JLEV)=1.0E-05
      QSAT = EPSILO*ESAT(MAX(TEC(JHOR,JLEV),100.))/PEC(JHOR-JSUB,JLEV)
      IF (QSAT.GT.1.0E-05) RHEC(JHOR-JSUB,JLEV)=
     =    MAX(MIN(QEC(JHOR,JLEV)/QSAT,1.),RHEC(JHOR-JSUB,JLEV))
  330 CONTINUE
C
C***********************************************************************
C<A NAME="s4.0">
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
C<A NAME="s5.">
C*       5. INTERPOLATE IN BOUNDARY LAYER WITH ETA
C*          AS VERTICAL COORDINATE
C
      JSBLT = MAX(1,JBLT-NOVBLT)
      DO 590 JLEV=JSBLT,NLEV
C
      IF( ETA(JLEV).LE.ETAEC(1) ) THEN
         JL1 = 1
         W1 = 1.
         W2 = 0.
      ELSE IF( ETA(JLEV).GE.ETAEC(NLEVEC) ) THEN
         JL1 = NLEVEC - 1
         W1 = 0.
         W2 = 1.
      ELSE
         DO 570 JLEVEC=1,NLEVEC-1
         IF( ETA(JLEV).GE.ETAEC(JLEVEC) .AND.
     X       ETA(JLEV).LT.ETAEC(JLEVEC+1) ) THEN
            JL1 = JLEVEC
            W2 = LOG(       ETA(JLEV)/ETAEC(JLEVEC) )/
     X           LOG( ETAEC(JLEVEC+1)/ETAEC(JLEVEC) )
            W1 = 1. - W2
         ENDIF
  570    CONTINUE
      ENDIF
C
      DO 580 JHOR=JSTART,JSTOP
      PTPBL(JHOR-JSUB,JLEV) = W1*PTEC(JHOR-JSUB,JL1) +
     X                        W2*PTEC(JHOR-JSUB,JL1+1)
      RHPBL(JHOR-JSUB,JLEV) = W1*RHEC(JHOR-JSUB,JL1) +
     X                        W2*RHEC(JHOR-JSUB,JL1+1)
c
       DO JSCA = 1,NSCA
          SCAPBL(JHOR-JSUB,JLEV,JSCA)= 
     X    W1*SCAEC(JHOR,JL1  ,JSCA) +
     X    W2*SCAEC(JHOR,JL1+1,JSCA)
       ENDDO
c
      UPBL(JHOR-JSUB,JLEV)  = W1*UEC(JHOR,JL1) +
     X                        W2*UEC(JHOR,JL1+1)
      VPBL(JHOR-JSUB,JLEV)  = W1*VEC(JHOR,JL1) +
     X                        W2*VEC(JHOR,JL1+1)
  580 CONTINUE
C
  590 CONTINUE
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
C<A NAME="s6.">
C*       6. COMPUTE PRESSURES FOR SMALL-SCALE FIELDS AND
C*          INTERPOLATE IN FREE ATMOSPHERE WITH PRESSURE
C*          AS VERTICAL COORDINATE
C
      DO 620 JLEV=1,NLEV
      DO 610 JHOR=JSTART,JSTOP
      PETA(JHOR-JSUB,JLEV)   = AF(JLEV) + BF(JLEV)*PS(JHOR)
      PUETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSU(JHOR-JSUB)
      PVETA(JHOR-JSUB,JLEV)  = AF(JLEV) + BF(JLEV)*PSV(JHOR-JSUB)
      PEH(JHOR-JSUB,JLEV+1)  = AH(JLEV+1) + BH(JLEV+1)*PS(JHOR)
      PEHL(JHOR-JSUB,JLEV+1) =  LOG( PEH(JHOR-JSUB,JLEV+1) )
  610 CONTINUE
  620 CONTINUE
C
      DO 650 JLEV=1,JBLT
C
      CALL VINT(JSTART,JSTOP,NLEVEC,TEC,LONDIM*LATDIM,       0,
     X                              PEC,        JPHOR,    JSUB,
     X                        T(1,JLEV),LONDIM*LATDIM,       0,
     X                     PETA(1,JLEV),        JPHOR,    JSUB)
C
      CALL VINT(JSTART,JSTOP,NLEVEC,RHEC,       JPHOR,    JSUB,
     X                              PEC,        JPHOR,    JSUB,
     X                       RH(1,JLEV),        JPHOR,    JSUB,
     X                     PETA(1,JLEV),        JPHOR,    JSUB)
C
      DO JSCA = 1, NSCA
      CALL VINT(JSTART,JSTOP,NLEVEC,SCAEC(:,:,JSCA),LONDIM*LATDIM,
     x      0,
     X                              PEC,        JPHOR,    JSUB,
     X                      SCA(1,JLEV,JSCA),LONDIM*LATDIM,       0,
     X                     PETA(1,JLEV),        JPHOR,    JSUB)
      ENDDO
C
      CALL VINT(JSTART,JSTOP,NLEVEC,UEC,LONDIM*LATDIM,       0,
     X                             PUEC,        JPHOR,    JSUB,
     X                        U(1,JLEV),LONDIM*LATDIM,       0,
     X                    PUETA(1,JLEV),        JPHOR,    JSUB)
C
      CALL VINT(JSTART,JSTOP,NLEVEC,VEC,LONDIM*LATDIM,       0,
     X                             PVEC,        JPHOR,    JSUB,
     X                        V(1,JLEV),LONDIM*LATDIM,       0,
     X                    PVETA(1,JLEV),        JPHOR,    JSUB)
C
  650 CONTINUE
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
C<A NAME="s7.">
C*       7. COMPUTE BOUNDARY LAYER TEMPERATURE CORRECTION FACTOR
C*          AND MERGE BOUNDARY LAYER AND FREE ATMOSPHERE
C*          PROFILES
C
      DO 703 JHOR=JSTART,JSTOP
      JBLTXX(JHOR-JSUB) = JBLT
  703 CONTINUE
C
      DO 705 JLEV=JBLT-1,JSBLT,-1
      DO 704 JHOR=JSTART,JSTOP
      IF( PETA(JHOR-JSUB,JLEV).GT.PEC(JHOR-JSUB,JBLTEC) )
     X                   JBLTXX(JHOR-JSUB) = JLEV
  704 CONTINUE
  705 CONTINUE
C
      DO 710 JHOR=JSTART,JSTOP
      JBLTX = JBLTXX(JHOR-JSUB)
      DTETA(JHOR-JSUB) = T(JHOR,JBLTX)*
     X     (REFPRE/PETA(JHOR-JSUB,JBLTX))**(RAIR/CPAIR)
     X           - PTPBL(JHOR-JSUB,JBLTX)
  710 CONTINUE
C
      DO 730 JLEV=JSBLT,NLEV
      DO 720 JHOR=JSTART,JSTOP
      IF( JLEV.GE.JBLTXX(JHOR-JSUB)  )THEN
         T(JHOR,JLEV) = (PTPBL(JHOR-JSUB,JLEV)+DTETA(JHOR-JSUB))/
     X           (REFPRE/PETA(JHOR-JSUB,JLEV))**(RAIR/CPAIR)
         RH(JHOR-JSUB,JLEV) = RHPBL(JHOR-JSUB,JLEV)

         DO JSCA=1,NSCA
            SCA(JHOR,JLEV,JSCA) = SCAPBL(JHOR-JSUB,JLEV,JSCA)
         ENDDO

         U(JHOR,JLEV) = UPBL(JHOR-JSUB,JLEV)
         V(JHOR,JLEV) = VPBL(JHOR-JSUB,JLEV)
      ENDIF
  720 CONTINUE
  730 CONTINUE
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
C<A NAME="s8.">
C*       8. COMPUTE 500 HPA GEOPOTENTIAL FROM INTERPOLATED PROFILE,
C*          COMPARE WITH LARGE SCALE 500 HPA GEOPOTENTIAL AND
C*          CORRECT SURFACE PRESSURE SO THAT LARGE SCALE  AND
C*          SMALL SCALE GEOPOTENTIALS AGREE
C
      IF( LPSMOD ) THEN
C
         DO 810 JHOR=JSTART,JSTOP
         FI(JHOR-JSUB,NLEV+1) = FIS(JHOR)
  810    CONTINUE
C
         DO 830 JLEV=NLEV,2,-1
         DO 820 JHOR=JSTART,JSTOP
         QSAT = EPSILO*ESAT(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
         Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
         FI(JHOR-JSUB,JLEV) = FI(JHOR-JSUB,JLEV+1) +
     X         RAIR*(1.+EPSM1I*Q(JHOR,JLEV))*T(JHOR,JLEV)*
     X      ( PEHL(JHOR-JSUB,JLEV+1) - PEHL(JHOR-JSUB,JLEV) )
  820    CONTINUE
  830    CONTINUE
C
         DO 850 JLEV=NLEV,2,-1
         DO 840 JHOR=JSTART,JSTOP
         IF( PEH(JHOR-JSUB,JLEV).LT.50000. .AND.
     X       PEH(JHOR-JSUB,JLEV+1).GE.50000. ) THEN
            DFI(JHOR-JSUB) = FI500(JHOR) -
     X        (LOG(PEH(JHOR-JSUB,JLEV+1)/50000.)*
     X                   FI(JHOR-JSUB,JLEV) +
     X           LOG(50000./PEH(JHOR-JSUB,JLEV))*
     X               FI(JHOR-JSUB,JLEV+1) )/
     X     LOG(PEH(JHOR-JSUB,JLEV+1)/PEH(JHOR-JSUB,JLEV))
         ENDIF
  840    CONTINUE
  850    CONTINUE
C
         DO 860 JHOR=JSTART,JSTOP
         ZTV=(1.+EPSM1I*Q(JHOR,NLEV))*T(JHOR,NLEV)
         PS(JHOR) = PS(JHOR)*
     X         EXP( DFI(JHOR-JSUB)/(RAIR*ZTV) )
  860  CONTINUE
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
C<A NAME="s9.">
C*       9. COMPUTE CORRECTED PRESSURES AND
C*          CONVERT RELATIVE HUMIDITIES TO SPECIFIC HUMIDITIES
C
      DO 920 JLEV=1,NLEV
      DO 910 JHOR=JSTART,JSTOP
      PETA(JHOR-JSUB,JLEV) =  AF(JLEV) + BF(JLEV)*PS(JHOR)
      QSAT = EPSILO*ESAT(T(JHOR,JLEV))/PETA(JHOR-JSUB,JLEV)
      Q(JHOR,JLEV) = RH(JHOR-JSUB,JLEV)*QSAT
C
  910 CONTINUE
  920 CONTINUE
C
C----------------------------------------------------------------------
C
      IF( JSTOP.LT.NHOR ) THEN
         JSTART = JSTOP + 1
         GOTO 199
      ENDIF
C
C***********************************************************************
C***********************************************************************
C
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

      RETURN
C
      END
