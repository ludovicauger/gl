      SUBROUTINE GETGRBEC(LUNARC,NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,          &
     &                  t2m,td2m,rh2m,u10m,v10m,accprl,accprc,          &
     &                  gust,gus6,sn,pmslp,ntotal,mask,land_limit,      &
     &                  AFULL,BFULL,AHALF,BHALF,                        &
     &                  fip,tp,qp,rhp,up,vp,                            &
     &                  pres_t,nlev_t,err_ind,                          &
     &                  found_any_plev,found_any_mlev )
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
      INTEGER(KIND=jpim) ntyp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NLEV,NX,NY,nlev_t
      REAL(KIND=jprb) FIS(NX*NY),         PS(NX*NY),                    &
     &       T(NX*NY,NLEV),     Q(NX*NY,NLEV),                          &
     &       u(NX*NY,NLEV),     v(NX*NY,NLEV),                          &
     &     fip(NX*NY,nlev_t),  tp(NX*NY,nlev_t),                        &
     &      qp(NX*NY,nlev_t), rhp(NX*NY,nlev_t),                        &
     &      up(NX*NY,nlev_t),  vp(NX*NY,nlev_t),                        &
     &  pres_t(nlev_t),                                                 &
     &      ts(nx*ny),                                                  &
     &     t2m(nx,ny),  td2m(nx,ny),  rh2m(nx,ny),                      &
     &    u10m(nx*ny),       v10m(nx*ny),                               &
     &  accprl(nx*ny),     accprc(nx*ny),                               &
     &      sn(nx*ny),     gust(nx*ny),    gus6(nx*ny),                 &
     &      pmslp(nx*ny),     ntotal(nx*ny),fmask(nx*ny)
      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),                       &
     &        AHALF(nlev+1),BHALF(nlev+1),land_limit,                   &
     &        err_ind
      INTEGER(KIND=jpim) LUNARC

      INTEGER(KIND=jpim) ifclength,ii,jj

      LOGICAL mask(nx*ny)
      LOGICAL found_any_plev, found_any_mlev

      TYPE(gribkey)  :: key

!-----------------------------------------------------------------------

!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) IERR,ILEV,lenm1,lenm6,keyf0
      REAL(KIND=jprb)    ZT2C, ZTD2C, ENUM, EDEN

!
!-----------------------------------------------------------------------
!
!*    4.0   OPEN THE FIELD DATA BASE FILE
!

!     LGRIBPRINT= .FALSE.
!     CALL GROPEN(LUNARC,'fort.10')
      CALL print_allkeys(glist%key,glist%nkey)
      key = glist%key(2)
      lenm1 = key%ff -1
      lenm6 = key%ff -6
      !print *,' lenm1 and lenm6;: ',lenm1,lenm6


!
! First try to read pressure level data if not already get
!

      found_any_plev = .FALSE.

      IF ( .not. found_any_mlev ) THEN

        key%ttt = 100
        DO 400 ilev=1,nlev_t

          key%lll = NINT(pres_t(ilev))

          !
          ! Temperature
          !

          key%ppp = 130
          CALL gread(LUNARC,NX,NY,key,tp(:,ilev))
          IF ( key%pos == -1 ) tp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! Specific humidity
          !

          key%ppp = 133
          CALL gread(LUNARC,NX,NY,key,qp(:,ilev))
          IF ( key%pos == -1 ) qp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )


          !
          ! Relative humidity
          !

          key%ppp = 157
          CALL gread(LUNARC,NX,NY,key,rhp(:,ilev))
          IF ( key%pos == -1 ) THEN
            rhp(:,ilev) = err_ind
          ELSE
            rhp(:,ilev) = rhp(:,ilev)/100._jprb
          ENDIF
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! U-component
          !

          key%ppp = 131
          CALL gread(LUNARC,NX,NY,key,up(:,ilev))
          IF ( key%pos == -1 ) up(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! V-component
          !

          key%ppp = 132
          CALL gread(LUNARC,NX,NY,key,vp(:,ilev))
          IF ( key%pos == -1 ) vp(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

          !
          ! Geopotential
          !

          key%ppp = 129
          CALL gread(LUNARC,NX,NY,key,fip(:,ilev))
          IF ( key%pos == -1 ) fip(:,ilev) = err_ind
          found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

 400    CONTINUE

      ENDIF



!
!-----------------------------------------------------------------------
!
!*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
!
!*             5.1  READ FIS
!
      key%TTT = 109
      key%ppp = 129
      key%lll = 001

! for forecast time, grbfile contains topo height at analysis time
      ifclength=key%FF
      key%FF=0
      CALL GREAD(LUNARC,NX,NY,KEY,FIS)
      key%FF=ifclength

!
!
!*             5.2  READ PS
!
      key%TTT = 109
      key%ppp = 152
      key%lll = 001
      CALL GREAD(LUNARC,NX,NY,KEY,PS)
      IF (MAXVAL(PS) < 100._jprb ) PS = EXP(PS)
!
!
!*              5.3  READ MODEL LEVEL FIELDS
!
      IF ( .NOT. found_any_plev .and. .NOT. found_any_mlev) THEN

        KEY%TTT = 109
        DO 500 ILEV=1,NLEV
           KEY%LLL = ILEV
!
!
!*                5.3.3  TEMPERATURE
!
           key%ppp = 130
           CALL GREAD(LUNARC,NX,NY,KEY,T(:,ILEV))
           IF ( key%pos == -1 ) T(:,ilev) = err_ind
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.4  HUMIDITY
!
           key%ppp = 133
           CALL GREAD(LUNARC,NX,NY,KEY,Q(:,ILEV))
           IF ( key%pos == -1 ) Q(:,ilev) = err_ind
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.3  U COMPONENT
!
           key%ppp = 131
           CALL GREAD(LUNARC,NX,NY,KEY,U(:,ILEV))
           IF ( key%pos == -1 ) U(:,ilev) = err_ind
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!
!
!*                5.3.4  V COMPONENT
!
           key%ppp = 132
           CALL GREAD(LUNARC,NX,NY,KEY,V(:,ILEV))
           IF ( key%pos == -1 ) V(:,ilev) = err_ind
           found_any_mlev = ( found_any_mlev .OR. ( key%pos /= -1 ) )
!

  500   CONTINUE

      ENDIF

!
!*             5.4  2 metre temperature
!
      key%TTT = 001
      key%ppp = 167
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,T2M)
!
!
!*             5.5  2 metre relative humidity
!
      key%TTT = 001
      key%ppp = 168
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TD2M)

! Convert dewpoint to relative humidity (0 to 1)

      DO II=1,NX
        DO JJ=1,NY

         ZT2C  = T2M(II,JJ)  - 273.15_jprb
         ZTD2C = TD2M(II,JJ) - 273.15_jprb

         ENUM=610.78_jprb * exp((17.27_jprb*ZTD2C)/(237.3_jprb+ZTD2C))
         EDEN=6.112_jprb  * exp((17.67_jprb*ZT2C)/(243.5_jprb+ZT2C))

         RH2M(II,JJ) = ENUM/(EDEN*100._jprb)

        END DO
      END DO

!
!*             5.6  10 metre u wind component
!
      key%TTT = 001
      key%ppp = 165
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,U10M)
!
!
!*             5.7  10 metre v wind component
!
      key%TTT = 001
      key%ppp = 166
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,V10M)
!
!
!*             5.8  total precipitation
!
      key%TTT = 001
      key%ppp = 228
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)

      IF ( key%pos == -1 ) then
!
!        Try instead large scale precipitation
!
         key%TTT = 001
         key%ppp = 142
         key%lll = 000
         CALL GREAD(LUNARC,NX,NY,KEY,ACCPRL)
         IF ( key%pos == -1 ) THEN
           ACCPRL = err_ind
           ACCPRC = err_ind
         ELSE

!
!*             5.9  convective precipitation
!
          key%TTT = 001
          key%ppp = 143
          key%lll = 000
          CALL GREAD(LUNARC,NX,NY,KEY,ACCPRC)
          IF ( key%pos == -1 ) THEN
           ACCPRL = err_ind
           ACCPRC = err_ind
          ENDIF

         ENDIF

      ELSE
        ACCPRC=0._JPRB
      ENDIF
!
!
!*             5.10  surface temperature
!
      key%TTT = 001
      key%ppp = 235
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,TS)

!*             5.11  MSLP
!
      key%TTT = 001
      key%ppp = 151
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,PMSLP)

!     Wind gust, last 10 min

      key%TTT = 001
      key%ppp =  49
      key%lll = 000
      keyf0   = key%f0
      key%f0  = lenm1
      key%tri = 2
      CALL GREAD(LUNARC,NX,NY,KEY,gust)
      key%f0  =  keyf0

!     Wind gust, last 6 hour

      key%TTT = 001
      key%ppp = 123
      key%lll = 000
      !key%f0  = lenm6
      key%tri = 2
      CALL GREAD(LUNARC,NX,NY,KEY,gus6)
      !key%f0  = keyf0
      key%tri = 0

!     Snow

      key%TTT = 001
      key%ppp = 141
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,SN)

!     Total cloud cover

      key%TTT = 001
      key%ppp = 164
      key%lll = 000
      CALL GREAD(LUNARC,NX,NY,KEY,NTOTAL)

!     READ LSM
      key%TTT = 001
      key%ppp = 172
      key%lll = 000
! LSM only at analysis time
      ifclength=key%ff
      key%ff  = 0
      CALL GREAD(LUNARC,NX,NY,KEY,fmask)

      IF ( key%pos == -1 ) then
         MASK = .true.
         print *,' LAND/SEA MASK NOT FOUND, set MASK .true.'
      else
         MASK = (fmask >= land_limit )
         print *,' DEFINED LAND LIMIT USED: ',land_limit
      end if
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
