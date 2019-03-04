      PROGRAM obsextr
!
      use glkind, only: jpim,jprb
      use konstants, only : ini_constants
      implicit none
!
!     Extraction of synop and radiosonde data for verification purposes
!     Output of extracted data in a simple ASCII file
!
!     Nils Gustafsson, SMHI
!     19 February 1999
!
!-----------------------------------------------------------------------

      integer(kind=jpim), parameter :: version_flag = 4
      integer(kind=jpim), parameter :: maxsvar      = 20

      real(kind=jprb), parameter :: rhlim = 102._jprb
!
!     Look-up tables for water vapour satuartion pressure
!
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,estab_water,destab
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),           &
     &              estab_water(nstart:nstop)
!
      real(kind=jprb) esat,desdt,tt,esat_water
!
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))
!
!----------------------------------------------------------------------
!
!     namelist variables : Date and radiosonde data levels
!
      integer(kind=jpim) nlev_t_max
      parameter (nlev_t_max=15)
      real(kind=jprb) pres_t(nlev_t_max)
      integer(kind=jpim) nlev_t
      integer(kind=jpim) year,month,day,hour,synop_win,temp_win
      logical lonlywater,luse_list
      namelist/oextr/year,month,day,hour,nlev_t,pres_t,                 &
     &               lonlywater,luse_list,synop_win,temp_win
!
!-----------------------------------------------------------------------
!
!     arrays for SYNOP data
!
      integer(kind=jpim) n_dim_s,n_s,n_s_useful,n_v_useful
      parameter (n_dim_s=20000)
      integer(kind=jpim) stnr_s(n_dim_s)

      real(kind=jprb) lat_s(n_dim_s),lon_s(n_dim_s),                    &
     &     height_s(n_dim_s)
      real(kind=jprb), target :: allvar(maxsvar,n_dim_s)
      real(kind=jprb), pointer :: Ntotal_s(:),DD_s(:),                  &
     &         FF_s(:),TT_s(:),TD_s(:),RH_s(:),                         &
     &         PP_s(:),RR_s(:,:),VIS_s(:),                              &
     &         QQ_s(:),PS_s(:),                                         &
!     max/min temp
     &         TX_s(:),TM_s(:),                                         &
!     highest gust latest 10min and longer period
     &         GW_s(:),GM_s(:),                                         &
!     highest mean wind
     &         WX_s(:)

      logical :: useless_s(n_dim_s) ,useful_sv(maxsvar)
!
!-------------------------------------------------------------------------------
!
!     arrays for radiosonde (TEMP) data
!
      integer(kind=jpim) n_dim_t,n_t,n_t_useful
      parameter (n_dim_t=2000)
      character*20 nam_t(n_dim_t)
      character(len=40 ) :: cformat
      integer(kind=jpim) stnr_t(n_dim_t)
      real(kind=jprb) lat_t(n_dim_t),lon_t(n_dim_t),height_t(n_dim_t)
      real(kind=jprb) fi_t(nlev_t_max,n_dim_t),                         &
     &     tt_t(nlev_t_max,n_dim_t),                                    &
     &     td_t(nlev_t_max,n_dim_t),                                    &
     &     qq_t(nlev_t_max,n_dim_t),                                    &
     &     rh_t(nlev_t_max,n_dim_t),                                    &
     &     dd_t(nlev_t_max,n_dim_t),                                    &
     &     ff_t(nlev_t_max,n_dim_t)

      logical useless_t(n_dim_t)

      real(kind=jprb), allocatable :: wvar(:)

      character(LEN=6) :: desc(maxsvar)
      integer(kind=jpim) :: acct(maxsvar)
!
!-------------------------------------------------------------------------------
!
!     various declarations
!
      integer(kind=jpim) ierr
      integer(kind=jpim) unit
      integer(kind=jpim) j,jlev,k,kk
      character*20 filnam
!
!-------------------------------------------------------------------------------
!
!     Water vapour saturation pressure tables and constants
!
      call ini_constants
      call tabdef
!
!-------------------------------------------------------------------------------
!
!     Namelist defaults and read
!
      nlev_t = 5
      pres_t(1) = 850._jprb
      pres_t(2) = 700._jprb
      pres_t(3) = 500._jprb
      pres_t(4) = 300._jprb
      pres_t(5) = 200._jprb
!
      luse_list  = .false.
      lonlywater = .true.
      filnam     = ''
!
      synop_win  = 3600
      temp_win   = 21600

      read(5,oextr)
      write(6,oextr)
!
!-------------------------------------------------------------------------------
      if (luse_list) then
!
!     read station-list SYNOP (synop.list)
!
      unit = 20
      call rdsynoplist(unit,n_dim_s,n_s,                                &
     &              stnr_s,lat_s,lon_s,height_s)
!
!-------------------------------------------------------------------------------
!
!     read station-list TEMP (temp.list)
!
      unit = 20
      call rdtemplist(unit,n_dim_t,n_t,                                 &
     &            nam_t,stnr_t,lat_t,lon_t)
!
      else
        n_s = n_dim_s
        n_t = n_dim_t
      endif

!-------------------------------------------------------------------------------
!
!     Set output array to missing value indicator
!

      allvar(:,:) = -99._jprb

      j=1
      ntotal_s => allvar(j,:)
      desc(j) = 'NN'
      acct(j) = 0

      j=j+1
      dd_s => allvar(j,:)
      desc(j) = 'DD'
      acct(j) = 0

      j=j+1
      ff_s => allvar(j,:)
      desc(j) = 'FF'
      acct(j) = 0

      j=j+1
      tt_s => allvar(j,:)
      desc(j) = 'TT'
      acct(j) = 0

      j=j+1
      td_s => allvar(j,:)
      desc(j) = 'TD'
      acct(j) = 0

      j=j+1
      rh_s => allvar(j,:)
      desc(j) = 'RH'
      acct(j) = 0

      j=j+1
      qq_s => allvar(j,:)
      desc(j) = 'QQ'
      acct(j) = 0

      j=j+1
      ps_s => allvar(j,:)
      desc(j) = 'PSS'
      acct(j) = 0

      j=j+1
      pp_s => allvar(j,:)
      desc(j) = 'PS'
      acct(j) = 0

      j=j+1
      vis_s => allvar(j,:)
      desc(j) = 'VI'
      acct(j) = 0

      j=j+1
      tx_s => allvar(j,:)
      desc(j) = 'TX'
      acct(j) = 0

      j=j+1
      tm_s => allvar(j,:)
      desc(j) = 'TN'
      acct(j) = 0

      j=j+1
      gw_s => allvar(j,:)
      desc(j) = 'GG'
      acct(j) = 0

      j=j+1
      gm_s => allvar(j,:)
      desc(j) = 'GX'
      acct(j) = 0

      j=j+1
      wx_s =>  allvar(j,:)
      desc(j) = 'FX'
      acct(j) = 0

      j=j+1
      rr_s => allvar(j:j+4,:)
      desc(j) = 'PE1'
      acct(j) = 1

      j=j+1
      desc(j) = 'PE3'
      acct(j) = 3

      j=j+1
      desc(j) = 'PE6'
      acct(j) = 6

      j=j+1
      desc(j) = 'PE'
      acct(j) = 12

      j=j+1
      desc(j) = 'PE24'
      acct(j) = 24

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
!
!-------------------------------------------------------------------------------
!
!     Read BUFR data file
!
      call verobs(luse_list,year,month,day,hour,                        &
     &            synop_win,temp_win,                                   &
     &            n_dim_s,n_s,stnr_s,                                   &
     &            ntotal_s,dd_s,ff_s,tt_s,td_s,pp_s,ps_s,               &
     &            rr_s,vis_s,                                           &
     &            TX_s,TM_s,GW_s,GM_s,WX_s,                             &
     &            lat_s,lon_s,height_s,                                 &
     &            n_dim_t,n_t,nlev_t_max,nlev_t,                        &
     &            stnr_t,lat_t,lon_t,height_t,                          &
     &            pres_t,fi_t,tt_t,td_t,dd_t,ff_t,                      &
     &            ierr)
!
      if( ierr .ne. 0 ) then
         write(6,*)' verobs error ierr=',ierr
         stop
      end if

      if ( .not. luse_list ) then
         call cross_check_station_id(n_s,stnr_s(1:n_s))
         call cross_check_station_id(n_t,stnr_t(1:n_t))
      endif
!
!-------------------------------------------------------------------------------
!
!     Check that geopotential has a monotonic increase
!
      do jlev=1,nlev_t-1
         if ( pres_t(jlev) < pres_t(jlev+1) ) then
            write(6,*)'Please give pressure as a monotonic list'
            write(6,*)pres_t(1:nlev_t)
            call abort
         endif
      end do

      do j=1,n_dim_t
         do jlev=1,nlev_t-1
            if ( ( fi_t(jlev,j) > fi_t(jlev+1,j)                        &
     &             .and. fi_t(jlev+1,j) > 0 ) .or.                      &
     &             fi_t(jlev,j) < 0._jprb ) then
                fi_t(jlev,j) = -99._jprb
            endif
         end do
      end do
!
!
!-------------------------------------------------------------------------------
!
!     Calculate relative humidities
!
      if (lonlywater) then
         do j=1,n_s
            if( tt_s(j) .gt. 100._jprb .and.                            &
     &          tt_s(j) .lt. 373._jprb .and.                            &
     &          td_s(j) .gt. 100._jprb .and.                            &
     &          td_s(j) .lt. 373._jprb ) then

                rh_s(j) = 100._jprb*esat_water(td_s(j))/                &
     &                              esat_water(tt_s(j))

              if ( rh_s(j) .gt. rhlim ) then
                rh_s(j) = -99._jprb
                td_s(j) = -99._jprb
                tt_s(j) = -99._jprb
              end if

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .and. td_s(j) .gt. 100._jprb)    &
     &            qq_s(j) = 0.622_jprb *                                &
     &            esat_water(td_s(j))/(ps_s(j)*100._jprb)

            end if
         end do
!
         do j=1,n_t
            do jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 100._jprb .and.                    &
                   tt_t(jlev,j) .lt. 373._jprb .and.                    &
                   td_t(jlev,j) .gt. 100._jprb .and.                    &
     &             td_t(jlev,j) .lt. 373._jprb            ) then
                   rh_t(jlev,j) = 100._jprb*esat_water(td_t(jlev,j))/   &
     &                                      esat_water(tt_t(jlev,j))
                 if ( rh_t(jlev,j) .gt. rhlim ) then
                   rh_t(jlev,j) = -99._jprb
                   td_t(jlev,j) = -99._jprb
                   tt_t(jlev,j) = -99._jprb
                 end if

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 100._jprb)                       &
     &             qq_t(jlev,j) = 0.622_jprb *                          &
     &                            esat_water(td_t(jlev,j)) /            &
     &                            (pres_t(jlev)*100._jprb)
               end if
            end do
         end do
      else
         do j=1,n_s
            if( tt_s(j) .gt. 100._jprb .and.                            &
     &          td_s(j) .gt. 100._jprb ) then
                rh_s(j) = 100._jprb*esat(td_s(j))/                      &
     &                              esat(tt_s(j))

              if ( rh_s(j) .gt. rhlim ) then
                rh_s(j) = -99._jprb
                td_s(j) = -99._jprb
                tt_s(j) = -99._jprb
              end if

              rh_s(j)=MIN(100._jprb,rh_s(j))

              if( ps_s(j) .gt. 0._jprb .and. td_s(j) .gt. 100._jprb)    &
     &            qq_s(j) = 0.622_jprb *                                &
     &            esat(td_s(j))/(ps_s(j)*100._jprb)

            end if
         end do
!
         do j=1,n_t
            do jlev=1,nlev_t
               if( tt_t(jlev,j) .gt. 100._jprb .and.                    &
     &             td_t(jlev,j) .gt. 100._jprb            ) then
                   rh_t(jlev,j) = 100._jprb*esat(td_t(jlev,j))/         &
     &                                 esat(tt_t(jlev,j))
                 if ( rh_t(jlev,j) .gt. rhlim ) then
                   rh_t(jlev,j) = -99._jprb
                   td_t(jlev,j) = -99._jprb
                   tt_t(jlev,j) = -99._jprb
                 end if

                 rh_t(jlev,j)=MIN(100._jprb,rh_t(jlev,j))

                 if( td_t(jlev,j) .gt. 100._jprb)                       &
     &             qq_t(jlev,j) = 0.622_jprb *                          &
     &                            esat(td_t(jlev,j)) /                  &
     &                            (pres_t(jlev)*100._jprb)
               end if
            end do
         end do
      endif
!
!-------------------------------------------------------------------------------
!
!     Check missing value indicator
!
      useless_s = .false.
      n_s_useful = 0
      do j=1,n_s
         if ( ALL( abs( allvar(:,j) + 99._jprb) < 1.e-6_jprb ) ) then
            useless_s(j) = .true.
         else
            n_s_useful = n_s_useful + 1
         endif
      end do

      useful_sv = .true.
      do j=1,maxsvar
        useful_sv(j) =(ANY(abs(allvar(j,:)+99._jprb)>1.e-6_jprb))
      end do
      n_v_useful = count(useful_sv)
      ALLOCATE(wvar(n_v_useful))
!
      useless_t  = .false.
      n_t_useful = 0
      do j=1,n_t
         if (ALL(ABS(fi_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.            &
     &       ALL(ABS(td_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.            &
     &       ALL(ABS(ff_t(:,j)+99._jprb) < 1.e-6_jprb) .AND.            &
     &       ALL(ABS(tt_t(:,j)+99._jprb) < 1.e-6_jprb)      ) then
            useless_t(j) = .true.
         else
            n_t_useful = n_t_useful + 1
         endif

      end do
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!     write output ascii file
!
  998 format(1x,3i6)
 1000 format(1x,i5.5,2F9.3,F8.1)
 1001 format(1x,f5.0,f7.0,f6.1,f6.1,f5.0,f5.0,en13.3e2,f6.1)
!
      cformat='(1x,i7.7,2f9.3,f8.1,XXen13.4e2)'
      write(cformat(21:22),'(I2.2)')n_v_useful
      write(filnam,'(a4,i4,3i2.2)')'vobs',year,month,day,hour
!
      open(16,file=filnam,form='formatted',status='unknown')
!
      write(16,998)n_s_useful,n_t_useful,version_flag
      write(16,*)n_v_useful
      do j=1,maxsvar
        if ( useful_sv(j) )                                             &
     &   write(16,*)desc(j),acct(j)
      enddo

!
      do j=1,n_s
         if ( useless_s(j)) cycle
         kk = 1
         do k=1,maxsvar
           if ( useful_sv(k) ) then
             wvar(kk) = allvar(k,j)
             kk = kk + 1
           endif
         enddo

         write(16,cformat)stnr_s(j),lat_s(j),lon_s(j),                  &
     &              height_s(j),wvar

      end do
!
      write(16,*)nlev_t
      write(16,*)8
      write(16,*)'PP',0
      write(16,*)'FI',0
      write(16,*)'TT',0
      write(16,*)'RH',0
      write(16,*)'DD',0
      write(16,*)'FF',0
      write(16,*)'QQ',0
      write(16,*)'TD',0

      do j=1,n_t
         if ( useless_t(j)) cycle
         write(16,1000)stnr_t(j),lat_t(j),lon_t(j),                     &
     &                 height_t(j)
         do jlev=1,nlev_t
            write(16,1001)pres_t(jlev),fi_t(jlev,j),                    &
     &                    tt_t(jlev,j),rh_t(jlev,j),                    &
     &                    dd_t(jlev,j),ff_t(jlev,j),                    &
     &                    qq_t(jlev,j),td_t(jlev,j)
         end do
      end do
!
      close(16)
!
      END PROGRAM
