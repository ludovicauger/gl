      SUBROUTINE GETGRBEC(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                  t2m,td2m,rh2m,u10m,v10m,accprl,accprc,
     x                  qs,sn,pmslp,ntotal,mask,land_limit,
     X                  AFULL,BFULL,AHALF,BHALF,
     X                  LUNARC)
C

      USE glkind, ONLY: jpim,jprb
      USE TYPES
      USE GRIBLIST

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) ntyp,ityp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NLEV,NX,NY
      REAL(KIND=jprb) FIS(NX*NY),         PS(NX*NY),
     X       T(NX*NY,NLEV),     Q(NX*NY,NLEV),
     X       u(NX*NY,NLEV),     v(NX*NY,NLEV),
     x      ts(nx*ny),
     x     t2m(nx,ny),  td2m(nx,ny),  rh2m(nx,ny),
     x    u10m(nx*ny),       v10m(nx*ny),
     x  accprl(nx*ny),     accprc(nx*ny),
     x      qs(nx*ny),         sn(nx*ny),
     x      pmslp(nx*ny),     ntotal(nx*ny),fmask(nx*ny),
     x  twork(nx*ny,ntyp),fwork(nx*ny,ntyp),work(nx*ny)
      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit
      INTEGER(KIND=jpim) LUNARC

      INTEGER(KIND=jpim) ifclength,ii,jj

      LOGICAL mask(nx*ny)

      TYPE(gribkey)  :: key
      TYPE(geometry) :: geo

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER(KIND=jpim) IERR,ILEV
      REAL(KIND=jprb)    ZT2C, ZTD2C, ENUM, EDEN

C
C-----------------------------------------------------------------------
C
C*    4.0   OPEN THE FIELD DATA BASE FILE
C

!     LGRIBPRINT= .FALSE.
!     CALL GROPEN(LUNARC,'fort.10')
      !CALL print_allkeys(glist%key,glist%nkey)
      key = glist%key(2)
C
C-----------------------------------------------------------------------
C
C*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
C
C*             5.1  READ FIS
C
      key%TTT = 109
      key%ppp = 129
      key%lll = 001

C for forecast time, grbfile contains topo height at analysis time
      ifclength=key%FF
      key%FF=0
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
      key%FF=ifclength

C
C
C*             5.2  READ PS
C
      key%TTT = 109
      key%ppp = 152
      key%lll = 001
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
      IF (MAXVAL(PS) < 100._jprb ) PS = EXP(PS)
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      KEY%TTT = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
      key%ppp = 130
      CALL GREAD(LUNARC,NX,NY,KEY,T(:,ILEV))
C
C
C*                5.3.4  HUMIDITY
C
      key%ppp = 133
      CALL GREAD(LUNARC,NX,NY,KEY,Q(:,ILEV))
C
C
C*                5.3.3  U COMPONENT
C
      key%ppp = 131
      CALL GREAD(LUNARC,NX,NY,KEY,U(:,ILEV))
C
C
C*                5.3.4  V COMPONENT
C
      key%ppp = 132
      CALL GREAD(LUNARC,NX,NY,KEY,V(:,ILEV))
C

  500 CONTINUE
C
C*             5.4  2 metre temperature
C
      key%TTT = 001
      key%ppp = 167
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
C
C
C*             5.5  2 metre relative humidity
C
      key%TTT = 001
      key%ppp = 168
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TD2M)

C Convert dewpoint to relative humidity (0 to 1)

      DO II=1,NX
	DO JJ=1,NY

         ZT2C  = T2M(II,JJ)  - 273.15_jprb
         ZTD2C = TD2M(II,JJ) - 273.15_jprb

         ENUM=610.78_jprb * exp((17.27_jprb*ZTD2C)/(237.3_jprb+ZTD2C))
         EDEN=6.112_jprb  * exp((17.67_jprb*ZT2C)/(243.5_jprb+ZT2C))

         RH2M(II,JJ) = ENUM/(EDEN*100._jprb)

        END DO
      END DO

C
C*             5.6  10 metre u wind component
C
      key%TTT = 001
      key%ppp = 165
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
C
C
C*             5.7  10 metre v wind component
C
      key%TTT = 001
      key%ppp = 166
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
C
C
C*             5.8  large scale precipitation
C
      key%TTT = 001
      key%ppp = 142
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
C
C*             5.9  convective precipitation
C
      key%TTT = 001
      key%ppp = 143
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRC)
C
C
C*             5.10  surface temperature
C
      key%TTT = 001
      key%ppp = 235
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TS)

C*             5.11  MSLP
C
      key%TTT = 001
      key%ppp = 151
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSLP)
C


      IF (key%pos == -1 ) THEN

         WRITE(6,*)'Read tiled temperature'

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,fwork(:,ITYP))
         ENDDO

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 011
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,twork(:,ITYP))
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99._jprb,
     $                 TWORK,TS,FWORK,WORK)

      ENDIF

C     Snow

      key%TTT = 001
      key%ppp = 141
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,SN)

      IF (key%pos == -1 ) THEN

         WRITE(6,*)'Read tiled snow'

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,fwork(:,ITYP))
         ENDDO

         DO ITYP=1,NTYP
            key%TTT = 105
            key%ppp = 066
            key%lll = 900 + ITYP
            CALL GREAD(LUNARC,NX,NY,KEY,twork(:,ITYP))
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99._jprb,
     $                 TWORK,SN,FWORK,WORK)

      ENDIF

C Skip roughness
C      key%TTT = 105
C      key%ppp = 083
C      key%lll = 000
C      CALL GREAD(LUNARC,NX,NY,KEY,Z0)

C     Total cloud cover

      key%TTT = 001
      key%ppp = 164
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

C     READ LSM
      key%TTT = 001
      key%ppp = 172
      key%lll = 000
C LSM only at analysis time
      ifclength=key%FF
      key%FF=0
      CALL GREAD(LUNARC,NX,NY,KEY,fmask)
      MASK = (fmask >= land_limit ) 
      key%FF=ifclength



C
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
 1000 CONTINUE
      CALL PBCLOSE(LUNARC,IERR)
C
C-----------------------------------------------------------------------
C
C*      7.0 EXTRACT DDR INFORMATION
C
C
      AFULL = glist%afull
      BFULL = glist%bfull

      ahalf(nlev+1) = 0.0_jprb
      bhalf(nlev+1) = 1.0_jprb
c
      do ilev=nlev,1,-1
         ahalf(ilev) = 2.0_jprb*afull(ilev) - ahalf(ilev+1)
         bhalf(ilev) = 2.0_jprb*bfull(ilev) - bhalf(ilev+1)
      end do

c
C-----------------------------------------------------------------------
C

      RETURN
      END
