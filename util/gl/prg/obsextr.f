      PROGRAM obsextr
c 
      use glkind, only: jpim,jprb
      implicit none
c
c     Extraction of synop and radiosonde data for verification purposes
c     Output of extracted data in a simple ASCII file
c
c     Nils Gustafsson, SMHI
c     19 February 1999
c
c-----------------------------------------------------------------------

      integer(kind=jpim), parameter :: version_flag = 2

      real(kind=jprb), parameter :: rhlim = 102._jprb
c
c     Look-up tables for water vapour satuartion pressure
c
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
c
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
c
      real(kind=jprb) estab,estab_water,destab
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
      real(kind=jprb) esat,desdt,tt,esat_water
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
c
c----------------------------------------------------------------------
c
c     namelist variables : Date and radiosonde data levels
c
      integer(kind=jpim) nlev_t_max
      parameter (nlev_t_max=15)
      real(kind=jprb) pres_t(nlev_t_max)
      integer(kind=jpim) nlev_t
      integer(kind=jpim) year,month,day,hour,synop_win,temp_win
      logical lonlywater,luse_list
      namelist/oextr/year,month,day,hour,nlev_t,pres_t,
     x               lonlywater,luse_list,synop_win,temp_win
c
c-----------------------------------------------------------------------
c
c     arrays for SYNOP data
c
      integer(kind=jpim) n_dim_s,n_s,n_s_useful
      parameter (n_dim_s=20000)
      character*40 nam_s(n_dim_s)
      integer(kind=jpim) stnr_s(n_dim_s)

      real(kind=jprb) lat_s(n_dim_s),lon_s(n_dim_s),
     x     height_s(n_dim_s)
      real(kind=jprb) Ntotal_s(n_dim_s),DD_s(n_dim_s),
     x         FF_s(n_dim_s),TT_s(n_dim_s),
     x         TD_s(n_dim_s),RH_s(n_dim_s),
     x         PP_s(n_dim_s),RR_s(n_dim_s),
     x         VIS_s(n_dim_s),
     x         QQ_s(n_dim_s),PS_s(n_dim_s),
c     max/min temp
     $         TX_s(n_dim_s),TM_s(n_dim_s),
c     highest gust latest 10min and longer period
     $         GW_s(n_dim_s),GM_s(n_dim_s),
c     highest mean wind 
     $         WX_s(n_dim_s)
      logical useless_s(n_dim_s) 
c
c-------------------------------------------------------------------------------
c
c     arrays for radiosonde (TEMP) data
c
      integer(kind=jpim) n_dim_t,n_t,n_t_useful
      parameter (n_dim_t=2000)
      character*20 nam_t(n_dim_t)
      integer(kind=jpim) stnr_t(n_dim_t)
      real(kind=jprb) lat_t(n_dim_t),lon_t(n_dim_t),height_t(n_dim_t)
      real(kind=jprb) fi_t(nlev_t_max,n_dim_t),
     x     tt_t(nlev_t_max,n_dim_t),
     x     td_t(nlev_t_max,n_dim_t),
     x     qq_t(nlev_t_max,n_dim_t),
     x     rh_t(nlev_t_max,n_dim_t),
     x     dd_t(nlev_t_max,n_dim_t),
     x     ff_t(nlev_t_max,n_dim_t)

      logical useless_t(n_dim_t) 
c
c-------------------------------------------------------------------------------
c
c     various declarations
c
      integer(kind=jpim) ierr
      integer(kind=jpim) unit
      integer(kind=jpim) j,jlev
      character*20 filnam
c
c-------------------------------------------------------------------------------
c
c     Water vapour saturation pressure tables
c
      call tabdef
c
c-------------------------------------------------------------------------------
c
c     Namelist defaults and read
c
      nlev_t = 5
      pres_t(1) = 850._jprb
      pres_t(2) = 700._jprb
      pres_t(3) = 500._jprb
      pres_t(4) = 300._jprb
      pres_t(5) = 200._jprb
c
      luse_list  = .false.
      lonlywater = .true.
      filnam     = ''
c
      synop_win  = 3600
      temp_win   = 21600

      read(5,oextr)
      write(6,oextr)
c
c-------------------------------------------------------------------------------
      if (luse_list) then
c
c     read station-list SYNOP (synop.list)
c
      unit = 20
      call rdsynoplist(unit,n_dim_s,n_s,
     x              stnr_s,lat_s,lon_s,height_s)
c
c-------------------------------------------------------------------------------
c
c     read station-list TEMP (temp.list)
c
      unit = 20
      call rdtemplist(unit,n_dim_t,n_t,
     x            nam_t,stnr_t,lat_t,lon_t)
c
      else
        n_s = n_dim_s
        n_t = n_dim_t
      endif

c-------------------------------------------------------------------------------
c
c     Set output array to missing value indicator
c
      do j=1,n_dim_s
         ntotal_s(j) = -99._jprb
         dd_s(j) = -99._jprb
         ff_s(j) = -99._jprb
         tt_s(j) = -99._jprb
         td_s(j) = -99._jprb
         rh_s(j) = -99._jprb
         qq_s(j) = -99._jprb
         pp_s(j) = -99._jprb
         ps_s(j) = -99._jprb
         rr_s(j) = -99._jprb
         vis_s(j) = -99._jprb
         TX_s(j) = -99._jprb
         TM_s(j) = -99._jprb
         GW_s(j) = -99._jprb
         GM_s(j) = -99._jprb
         WX_s(j) = -99._jprb
      end do
c
      do j=1,n_dim_t
         do jlev=1,nlev_t_max
            fi_t(jlev,j) = -99._jprb
            tt_t(jlev,j) = -99._jprb
            td_t(jlev,j) = -99._jprb
            qq_t(jlev,j) = -99._jprb
            rh_t(jlev,j) = -99._jprb
            dd_t(jlev,j) = -99._jprb
            ff_t(jlev,j) = -99._jprb
         end do
      end do
c
c-------------------------------------------------------------------------------
c
c     Read BUFR data file
c
      call verobs(luse_list,year,month,day,hour,
     x            synop_win,temp_win,
     x            n_dim_s,n_s,stnr_s,
     x            ntotal_s,dd_s,ff_s,tt_s,td_s,pp_s,ps_s,
     x            rr_s,vis_s,
     $            TX_s,TM_s,GW_s,GM_s,WX_s,
     $            lat_s,lon_s,height_s,
     x            n_dim_t,n_t,nlev_t_max,nlev_t,
     x            stnr_t,lat_t,lon_t,height_t,
     x            pres_t,fi_t,tt_t,td_t,dd_t,ff_t,
     x            ierr)
c
      if( ierr .ne. 0 ) then
         write(6,*)' verobs error ierr=',ierr
         stop
      end if

      if ( .not. luse_list ) then
         call cross_check_station_id(n_s,stnr_s(1:n_s))
         call cross_check_station_id(n_t,stnr_t(1:n_t))
      endif
c
c-------------------------------------------------------------------------------
c
c     Check that geopotential has a monotonic increase
c
      do jlev=1,nlev_t-1
         if ( pres_t(jlev) < pres_t(jlev+1) ) then
            write(6,*)'Please give pressure as a monotonic list'
            write(6,*)pres_t(1:nlev_t)
            call abort
         endif
      end do

      do j=1,n_dim_t
         do jlev=1,nlev_t-1
            if ( ( fi_t(jlev,j) > fi_t(jlev+1,j) 
     +             .and. fi_t(jlev+1,j) > 0 ) .or. 
     +             fi_t(jlev,j) < 0._jprb ) then
                fi_t(jlev,j) = -99._jprb
            endif
         end do
      end do
c
c
c-------------------------------------------------------------------------------
c
c     Calculate relative humidities
c
      if (lonlywater) then
         do j=1,n_s
            if( tt_s(j) .gt. 0._jprb .and. td_s(j) .gt. 0._jprb ) then

                rh_s(j) = 100._jprb*esat_water(td_s(j))/
     x                              esat_water(tt_s(j))

              if ( rh_s(j) .gt. rhlim ) then
                rh_s(j) = -99._jprb
                td_s(j) = -99._jprb
                tt_s(j) = -99._jprb
              end if

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .and. td_s(j) .gt. 0._jprb) 
     x            qq_s(j) = 0.622_jprb * 
     x            esat_water(td_s(j))/(ps_s(j)*100._jprb)

            end if
         end do
c
         do j=1,n_t
            do jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 0._jprb .and. 
     x             td_t(jlev,j) .gt. 0._jprb            ) then
                   rh_t(jlev,j) = 100._jprb*esat_water(td_t(jlev,j))/
     x                                      esat_water(tt_t(jlev,j))
                 if ( rh_t(jlev,j) .gt. rhlim ) then
                   rh_t(jlev,j) = -99._jprb
                   td_t(jlev,j) = -99._jprb
                   tt_t(jlev,j) = -99._jprb
                 end if

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 0._jprb) 
     x             qq_t(jlev,j) = 0.622_jprb * 
     x                            esat_water(td_t(jlev,j)) /
     x                            (pres_t(jlev)*100._jprb)
               end if
            end do
         end do
      else
         do j=1,n_s
            if( tt_s(j) .gt. 0._jprb .and. td_s(j) .gt. 0._jprb ) then
                rh_s(j) = 100._jprb*esat(td_s(j))/
     x                              esat(tt_s(j))

              if ( rh_s(j) .gt. rhlim ) then
                rh_s(j) = -99._jprb
                td_s(j) = -99._jprb
                tt_s(j) = -99._jprb
              end if

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .and. td_s(j) .gt. 0._jprb) 
     x            qq_s(j) = 0.622_jprb * 
     x            esat(td_s(j))/(ps_s(j)*100._jprb)

            end if
         end do
c
         do j=1,n_t
            do jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 0._jprb .and. 
     x             td_t(jlev,j) .gt. 0._jprb            ) then
                   rh_t(jlev,j) = 100._jprb*esat(td_t(jlev,j))/
     x                                 esat(tt_t(jlev,j))
                 if ( rh_t(jlev,j) .gt. rhlim ) then
                   rh_t(jlev,j) = -99._jprb
                   td_t(jlev,j) = -99._jprb
                   tt_t(jlev,j) = -99._jprb
                 end if

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 0._jprb) 
     x             qq_t(jlev,j) = 0.622_jprb * 
     x                            esat(td_t(jlev,j)) /
     x                            (pres_t(jlev)*100._jprb)
               end if
            end do
         end do
      endif
c
c-------------------------------------------------------------------------------
c
c     Check missing value indicator
c
      useless_s = .false.
      n_s_useful = 0
      do j=1,n_s
         if ( abs( ntotal_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     dd_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     ff_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     tt_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     td_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     rh_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     qq_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     pp_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     ps_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     vis_s(j) + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     tx_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     tm_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     gw_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     gm_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     wx_s(j)  + 99._jprb) < 1.e-6_jprb   .AND.
     +        abs(     rr_s(j)  + 99._jprb) < 1.e-6_jprb )  then
            useless_s(j) = .true.
         else 
            n_s_useful = n_s_useful + 1
         endif
      end do
c
      useless_t  = .false.
      n_t_useful = 0
      do j=1,n_t
         if (ALL(ABS(fi_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.
     +       ALL(ABS(td_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.
     +       ALL(ABS(ff_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.
     +       ALL(ABS(tt_t(:,j)+99._jprb) < 1.e-6_jprb)      ) then
            useless_t(j) = .true.
         else 
            n_t_useful = n_t_useful + 1
         endif
 
      end do
c
c-------------------------------------------------------------------------------
c-------------------------------------------------------------------------------
c
c     write output ascii file
c
  998 format(1x,3i6)
  999 format(1x,i5.5,2F9.3,F8.1,f5.0,f5.0,f6.1,
     x       f6.1,f6.1,f7.1,f8.2,en13.3e2,f8.0,f6.1,2f7.1,3f7.1)
 1000 format(1x,i5.5,2F9.3,F8.1)
 1001 format(1x,f5.0,f7.0,f6.1,f6.1,f5.0,f5.0,en13.3e2,f6.1)
c
      write(filnam,'(a4,i4,3i2.2)')'vobs',year,month,day,hour
c
      open(16,file=filnam,form='formatted',status='unknown')
c
      write(16,998)n_s_useful,n_t_useful,version_flag
      write(16,*)nlev_t
c
      do j=1,n_s
         if ( useless_s(j)) cycle
         write(16,999)stnr_s(j),lat_s(j),lon_s(j),
     x                height_s(j),
     x                Ntotal_s(j),
     x                dd_s(j),ff_s(j),tt_s(j),rh_s(j),
     x                pp_s(j),rr_s(j),qq_s(j),vis_s(j),
     x                td_s(j),
     $                TX_s(j),TM_s(j),GW_s(j),GM_s(j),WX_s(j)
      end do
c
      do j=1,n_t
         if ( useless_t(j)) cycle
         write(16,1000)stnr_t(j),lat_t(j),lon_t(j),
     x                 height_t(j)
         do jlev=1,nlev_t
            write(16,1001)pres_t(jlev),fi_t(jlev,j),
     x                    tt_t(jlev,j),rh_t(jlev,j),
     x                    dd_t(jlev,j),ff_t(jlev,j),
     x                    qq_t(jlev,j),td_t(jlev,j)
         end do
      end do
c
      close(16)
c
      end
