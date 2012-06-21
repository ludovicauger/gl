        subroutine wsfg(nwvcr,nbeam,iq_missingbeam,s0mean,theta,azimuth,
     &                  v)

!       Wind Speed First Guess: Computes a first guess of the wind speed,
!       based on the fore and aft beams

!       Method:
!               Assumes A1 very small, and then, provided that
!                       1. sigma0(2) and sigma0(4) same incidence angle
!                               (more or less)
!                       2. beams 2 and 4 perpendicular
!                               (more or less)
!               >>   ( sigma0(2) + sigma0(4) )/sqrt(2.) = D[theta(iwvc),wspeed]
!               So, we just have to build up a table that relates
!               D, iwvc and ws, go into the table with D and iwvc and find the
!               corresponding ws!!

!       Inputs:
!               - s0mean:       ( sigma0(2) + sigma0(4) )/2
!               - theta:        incidence angles of sigma0s
!       - azimuth:      spacecraft-relative azimuths for sigma0s

!       Outputs:
!               - v: first guess on wind speed for that riplet

!       Externals:
!               - INI_DI
!

      USE QTABDATA

      integer, intent(in)  :: nwvcr,iq_missingbeam(nwvcr)
      real,    intent(in)  :: s0mean(nwvcr)
      real,    intent(in)  :: theta(nwvcr,nbeam),azimuth(nwvcr,nbeam)
      real,    intent(out) :: v(nwvcr)


      real    DEFAULT
      parameter(DEFAULT = 1.7E38)

      real    dt(nwvcr)
      real    dold,dnew,DI(nWsStep,nwvcr),D
      integer kk,kk_elegido

      v(:) = 0.

      call INI_DI(nwvcr,nbeam,iq_missingbeam,theta,azimuth,DI)

      dt(:) = s0mean(:)*sqrt(2.)
      do jwvc = 1,nwvcr
        if (iq_missingbeam(jwvc).ne.99) then
          dold=999.
          kk_elegido = 0
          do kk = 1,nWsStep
            D = DI(kk,jwvc)
            dnew = ABS(D-DT(jwvc))
            if (dnew .lt. dold) then
              kk_elegido = kk
              dold = dnew
            endif
          enddo
          if (kk_elegido .eq. 0) then
            v(jwvc) = DEFAULT
          else
            v(jwvc)=min(max(float(kk_elegido)*WsStep,WsMin),WsMax)
          endif
        endif

      enddo

      end
