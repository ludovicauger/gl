      SUBROUTINE GETGRBNO(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,                 &
     &                  t2m,rh2m,u10m,v10m,accprl,accprc,               &
     &                  sn,pmslp,ntotal,vis,mask,land_limit,            &
     &                  AFULL,BFULL,AHALF,BHALF,                        &
     &                  LUNARC)
!

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE GRIBLIST

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) ntyp,ityp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NLEV,NX,NY
      REAL(KIND=jprb) FIS(NX*NY),         PS(NX*NY),                    &
     &       T(NX*NY,NLEV),     Q(NX*NY,NLEV),                          &
     &       u(NX*NY,NLEV),     v(NX*NY,NLEV),                          &
     &      ts(nx*ny),                                                  &
     &     t2m(nx*ny),        rh2m(nx*ny),                              &
     &    u10m(nx*ny),       v10m(nx*ny),                               &
     &  accprl(nx*ny),     accprc(nx*ny),                               &
     &      sn(nx*ny),                                                  &
     &      vis(nx*ny),                                                 &
     &      pmslp(nx*ny),     ntotal(nx*ny),fmask(nx*ny),               &
     &  twork(nx*ny,ntyp),fwork(nx*ny,ntyp),work(nx*ny)
      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),                       &
     &        AHALF(nlev+1),BHALF(nlev+1),land_limit
      INTEGER(KIND=jpim) LUNARC

      INTEGER(KIND=jpim) ifclength

      LOGICAL mask(nx*ny)

      TYPE(gribkey)  :: key

!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) IERR,ILEV
!
!-----------------------------------------------------------------------
!
!*    4.0   OPEN THE FIELD DATA BASE FILE
!

!     LGRIBPRINT= .FALSE.
!     CALL GROPEN(LUNARC,'fort.10')
      !CALL print_allkeys(glist%key,glist%nkey)
      key = glist%key(2)
!
!-----------------------------------------------------------------------
!
!*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
!
!*             5.1  READ FIS
!
      key%TTT = 105
      key%ppp = 006
      key%lll = 000

! for forecast time, grbfile contains topo height at analysis time
      ifclength=key%FF
      key%FF=0
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
      key%FF=ifclength

!
!
!*             5.2  READ PS
!
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
!
!
!*              5.3  READ MODEL LEVEL FIELDS
!
      KEY%TTT = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
!
!
!*                5.3.3  TEMPERATURE
!
      key%ppp = 011
      CALL GREAD(LUNARC,NX,NY,KEY,T(:,ILEV))
!
!
!*                5.3.4  HUMIDITY
!
      key%ppp = 051
      CALL GREAD(LUNARC,NX,NY,KEY,Q(:,ILEV))
!
!
!*                5.3.3  U COMPONENT
!
      key%ppp = 033
      CALL GREAD(LUNARC,NX,NY,KEY,U(:,ILEV))
!
!
!*                5.3.4  V COMPONENT
!
      key%ppp = 034
      CALL GREAD(LUNARC,NX,NY,KEY,V(:,ILEV))
!

  500 CONTINUE
!
!*             5.4  2 metre temperature
!
      key%TTT = 105
      key%ppp = 011
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
!
!
!*             5.5  2 metre relative humidity
!
      key%TTT = 105
      key%ppp = 052
      key%lll = 002
      CALL GREAD(LUNARC,NX,NY,KEY,RH2M)

!
!*             5.6  10 metre u wind component
!
      key%TTT = 105
      key%ppp = 033
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
!
!
!*             5.7  10 metre v wind component
!
      key%TTT = 105
      key%ppp = 034
      key%lll = 010
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
!
!
!*             5.8  large scale precipitation
!
      key%TTT = 105
      key%ppp = 062
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
!
!*             5.9  convective precipitation
!
      key%TTT = 105
      key%ppp = 063
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRC)
!
!
!*             5.10  surface temperature
!
      key%TTT = 105
      key%ppp = 011
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TS)

!*             5.11  MSLP
!
      key%TTT = 103
      key%ppp = 001
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSLP)
!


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

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99._jprb,                   &
     &                 TWORK,TS,FWORK,WORK)

      ENDIF

!     Snow

      key%TTT = 105
      key%ppp = 066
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

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99._jprb,                   &
     &                 TWORK,SN,FWORK,WORK)

      ENDIF

! Skip roughness
!      key%TTT = 105
!      key%ppp = 083
!      key%lll = 000
!      CALL GREAD(LUNARC,NX,NY,KEY,Z0)

!     Total cloud cover

      key%TTT = 105
      key%ppp = 071
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

!     Visibility

      key%TTT = 105
      key%ppp = 020
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,vis)
      IF (key%pos == -1 ) vis=-99._jprb

!     READ LSM
      key%TTT = 105
      key%ppp = 081
      key%lll = 000
! LSM only at analysis time
      ifclength=key%FF
      key%FF=0
      CALL GREAD(LUNARC,NX,NY,KEY,fmask)
      MASK = (fmask >= land_limit )
      key%FF=ifclength



!
!
!-----------------------------------------------------------------------
!
!*      6.0 CLOSE THE FIELD DATA BASE FILE
!
      CALL PBCLOSE(LUNARC,IERR)
!
!-----------------------------------------------------------------------
!
!*      7.0 EXTRACT DDR INFORMATION
!
!
      AFULL = glist%afull
      BFULL = glist%bfull

      ahalf(nlev+1) = 0.0_jprb
      bhalf(nlev+1) = 1.0_jprb
!
      do ilev=nlev,1,-1
         ahalf(ilev) = 2.0_jprb*afull(ilev) - ahalf(ilev+1)
         bhalf(ilev) = 2.0_jprb*bfull(ilev) - bhalf(ilev+1)
      end do

!
!-----------------------------------------------------------------------
!

      RETURN
      END
