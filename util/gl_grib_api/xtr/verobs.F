      subroutine verobs(luse_list,year,month,day,hour,
     x                  synop_win,temp_win,
     x                  n_dim_s,n_s,stnr_s,
     x                  nn_s,dd_s,ff_s,tt_s,td_s,pp_s,ps_s,
     x                  rr_s,vis_s,
     $                  tx_s,tm_s,gw_s,gm_s,
     $                  wx_s,
     $                  lat_s,lon_s,height_s,
     x                  n_dim_t,n_t,nlev_t_max,nlev_t,
     x                  stnr_t,lat_t,lon_t,height_t,
     x                  pres_t,fi_t,tt_t,td_t,dd_t,ff_t,
     x                  ierror)
 
      use glkind, only: jpim,jprb
      implicit none

c Input and output parameters

      logical luse_list 
      integer(kind=jpim) year,month,day,hour,synop_win,temp_win
      integer(kind=jpim)    n_dim_s,
     x               n_s,
     x               n_s_found,
     x        stnr_s(n_dim_s)
      real(kind=jprb)      nn_s(n_dim_s),
     x          dd_s(n_dim_s),
     x          ff_s(n_dim_s),
     x          tt_s(n_dim_s),
     x          td_s(n_dim_s),
     x          pp_s(n_dim_s),
     x          ps_s(n_dim_s),
     x          rr_s(5,n_dim_s),
     x         vis_s(n_dim_s),
     x         lat_s(n_dim_s),
     x         lon_s(n_dim_s),
     $         tx_s(n_dim_s),
     $         tm_s(n_dim_s),
     $         gw_s(n_dim_s),
     $         gm_s(n_dim_s),
     $         wx_s(n_dim_s),
     x      height_s(n_dim_s)
      integer(kind=jpim)    n_dim_t,
     x               n_t,
     x               n_t_found,
     x        nlev_t_max,
     x            nlev_t,
     x        stnr_t(n_dim_t)
      real(kind=jprb)     pres_t(nlev_t_max),
     x         lat_t(n_dim_t),
     x         lon_t(n_dim_t),
     x      height_t(n_dim_t)

      real(kind=jprb)       fi_t(nlev_t_max,n_dim_t),
     x           tt_t(nlev_t_max,n_dim_t),
     x           td_t(nlev_t_max,n_dim_t),
     x           dd_t(nlev_t_max,n_dim_t),
     x           ff_t(nlev_t_max,n_dim_t)
      integer(kind=jpim) ierror,ie_id,ie_synop_time,ie_temp_time

c-------------------------------------------------------------------------------

c Local declarations

      integer(kind=jpim) stnr

      real(kind=jprb) Ntotal,DD,FF,TT,TD,PP,PS,RR(5),FI,VIS,PRES,
     $     TMIN,TMAX,GWIND1,GWIND2,XWIND2

      character*16 filnam

      character*1 mode

      integer(kind=jpim) ipoint

      integer(kind=jpim) idim,idimc,ilen
      parameter (idim=300000)
      integer(kind=jpim) ibuf(idim)

      integer(kind=jpim) jsup,jsec0,jsec1,jsec2,jsec3,jsec4
      parameter (jsup=9,jsec0=3,jsec1=40,jsec2=4096,jsec3=4,jsec4=2)
      integer(kind=jpim)  ksup(jsup),ksec0(jsec0),ksec1(jsec1),
     x                    ksec2(jsec2),
     x                    ksec3(jsec3),ksec4(jsec4)
      integer(kind=jpim) kelem
      parameter (kelem=80000)
      character*24 cunits(kelem)
      integer(kind=jpim) kvals
      parameter (kvals=80000)
      character*80 cvals(kvals)
      real(kind=jprb) values(kvals)
      character*64 cnames(kvals)

      integer(kind=jpim) jpelem
      parameter (jpelem=20000)
      integer(kind=jpim) ntdlst(jpelem),ntdlen,ntdexp(jpelem),ntdexl

      integer(kind=jpim) i_bl,i_nr,stn_s_ind(1000000),
     x                   stn_t_ind(1000000)

      integer(kind=jpim) i,j,jj,j_stn,j_l,ierr,jlev,nlev_obs

      integer(kind=jpim) difftime_s(n_dim_s),
     x        difftime,difftime_t(n_dim_s),
     x        odate,otime,cdate,ctime


      real(kind=jprb) zeps,gravit


      logical lsynop,ltemp,found_any,skipthis,is_an_update

      integer(kind=jpim) difdtg

c-------------------------------------------------------------------------------

c Initialize constants etc.

      idimc = 8*idim

      zeps   = 0.001_jprb
      gravit = 9.80665_jprb

      n_s_found = 0
      n_t_found = 0
      stn_s_ind(:) = 0
      stn_t_ind(:) = 0
      difftime_s(:) = 7200

      cdate = year * 10000 + month * 100 + day
      ctime = hour * 10000

      ie_id=0
      ie_synop_time=0
      ie_temp_time=0

c-------------------------------------------------------------------------------

c Open the BUFR file

      write(filnam,'(''ob'',i4,3i2.2)')year,month,day,hour
      mode = 'r'

      WRITE(6,*)'OPEN:',TRIM(filnam)

      call pbopen(ipoint,filnam,mode,ierr)
      if( ierr .ne. 0 ) then
         write(6,*)' pbopen error ierr=',ierr
         ierror = -1
         return
         n_s = 0
         n_t = 0
      end if


c-------------------------------------------------------------------------------

c Start Loop over all BUFR file records

      read_loop : do 

c-------------------------------------------------------------------------------

c Read BUFR record, return if end of file or reading error

         call pbbufr(ipoint,ibuf,idimc,ilen,ierr)
         if( ierr .eq. -1 ) then

            call pbclose(ipoint,ierr)
            if( ierr .ne. 0 ) then
               write(6,*)' Error in pbclose ierr=',ierr
               ierror = -1
            else
               ierror = 0
            end if
            if ( .not. luse_list ) then
               n_s = n_s_found
               n_t = n_t_found
            endif

            WRITE(6,*)'n_s,n_t',n_s_found,n_t_found

            if ( ie_id .gt. 0 ) 
     x      write(6,*)'Stations skipped due to wrong id:',ie_id
            if ( ie_synop_time .gt. 0 ) 
     x      write(6,*)'Stations skipped due to wrong synop time:',
     x      ie_synop_time
            if ( ie_temp_time .gt. 0 ) 
     x      write(6,*)'Stations skipped due to wrong temp time:',
     x      ie_temp_time

            return

         else if( ierr .ne. 0 ) then
            write(6,*)' Error in pbbufr ierr=',ierr
            ierror = -1
            return
         end if

c-------------------------------------------------------------------------------

c Decode BUFR section 0-2 and check observation type

         call bus012(ilen,ibuf,ksup,ksec0,ksec1,ksec2,ierr)

         if( ierr .ne. 0 ) then
            write(6,*)' Error in bus012 ierr=',ierr
            cycle read_loop
         else if( ksec1(6) .eq. 0 ) then
            lsynop = .true.
            ltemp  = .false.
         else if( ksec1(6) .eq. 2 .and. ksec1(7) .eq. 101 ) then
            lsynop = .false.
            ltemp  = .true.
         else
            cycle read_loop
         end if

c-------------------------------------------------------------------------------

c Decode complete BUFR report

            call bufrex(ilen,ibuf,ksup,ksec0,ksec1,ksec2,ksec3,ksec4,
     x                  kelem,cnames,cunits,kvals,values,cvals,ierr)
            if( ierr .ne. 0 ) then
               write(6,*)' Error in bufrex ierr=',ierr
               cycle read_loop
            end if

c-------------------------------------------------------------------------------

c Create expanded descriptors list

            call busel(ntdlen,ntdlst,ntdexl,ntdexp,ierr)
            if( ierr .ne. 0 ) then
               write(6,*)' Error in busel ierr=',ierr
               cycle read_loop
            end if

c-------------------------------------------------------------------------------

c Check station-number and reporting time
            if( any(values(1:2) .ge. 1.e+38_jprb)) then
              write(6,*)'Cannot decode station id, skip this station',
     x                   values(1:2)

              ie_id=ie_id+1 
              cycle read_loop
            endif

            i_bl = nint(values(1))
            i_nr = nint(values(2))

            stnr = 1000*i_bl + i_nr

            if ( stnr > 1000000 ) cycle read_loop

            if ( lsynop ) then

             if( any(values(4:8) .ge. 1.e+38_jprb)) then
              write(6,*)'Cannot decode synop time, skip this station',
     x                   values(4:8)
              ie_synop_time = ie_synop_time + 1
              cycle read_loop
             endif

            odate = nint(values(4))*10000+
     x              nint(values(5))*100  +
     x              nint(values(6))
            otime = nint(values(7))*10000+
     x              nint(values(8))*100

            elseif ( ltemp ) then

             if( any(values(5:9) .ge. 1.e+38_jprb)) then
              write(6,*)'Cannot decode temp time, skip this station',
     x                   values(5:9)
              ie_temp_time = ie_temp_time + 1
              cycle read_loop
             endif

            odate = nint(values(5))*10000+
     x              nint(values(6))*100  +
     x              nint(values(7))
            otime = nint(values(8))*10000+
     x              nint(values(9))*100

            endif

            difftime =difdtg(odate,otime,cdate,ctime)
                   
            skipthis = .true.
            j_stn = 0

c Create a list of stations found in file
c           if (ltemp ) write(6,*)'TEMP  ',
c    x                  stnr,odate,otime,difftime
c           if (lsynop) write(6,*)'SYNOP ',
c    x                  stnr,values(09),values(10),values(11),difftime
 
         if( lsynop .AND. ABS(difftime) < synop_win ) then

            jj=stn_s_ind(stnr)
            is_an_update = .false.
            if ( jj /= 0 ) then
               if(ABS(difftime_s(jj)) < ABS(difftime)) then
                  cycle read_loop
               else
                  is_an_update = .true.
               endif
            endif

            if (luse_list) then
               do j_l=1,n_s
                  if( stnr.eq.stnr_s(j_l) ) then
                     j_stn = j_l
                     skipthis=.false.
                  end if
               end do
            else
              if ( is_an_update ) then
                 j_stn = jj
              else
                 j_stn = n_s_found + 1
              endif
              skipthis = .false.
            endif

         else if( ltemp .AND. ABS(difftime) < temp_win ) then

            jj=stn_t_ind(stnr)
            is_an_update = .false.
            if ( jj /= 0 ) then
               if(ABS(difftime_t(jj)) < ABS(difftime)) then
                  cycle read_loop
               else
                  is_an_update = .true.
               endif
            endif

            if (luse_list) then
               do j_l=1,n_t
                  if( stnr.eq.stnr_t(j_l) ) then
                     j_stn = j_l
                     skipthis=.false.
                  end if
               end do
            else
               if ( is_an_update ) then
                  j_stn = jj
               else
                  j_stn = n_t_found + 1
               end if
               skipthis = .false.
            endif

         else if( ltemp .AND. ABS(difftime) > temp_win ) then
            WRITE(6,*)'Skip temp',stnr,difftime
               write(6,*)'WMO:',values(1),values(2)
               write(6,*)'TYPE:',values(3)
               write(6,*)'DATE:',values(4:6)
               write(6,*)'TIME:',values(7:8)
               write(6,*)'LAT,LON:',values(9:10)
               write(6,*)'HEIGHT',values(11)
         
         end if

         if ( skipthis ) cycle read_loop

         if ( .false. ) then
               write(6,*)'WMO:',values(1),values(2)
               write(6,*)'TYPE:',values(3)
               write(6,*)'DATE:',values(4:6)
               write(6,*)'TIME:',values(7:8)
               write(6,*)'LAT,LON:',values(9:10)
               write(6,*)'HEIGHT',values(11)
         endif

c-------------------------------------------------------------------------------
         if ( lsynop .AND. values(11) > 1.0e+6_jprb ) cycle read_loop
c-------------------------------------------------------------------------------

c Extract reported values from SYNOP report

      if( lsynop ) then

          Ntotal=-99
          DD=-99
          FF=-99
          TT=-99
          TD=-99
          PP=-99
          PS=-99
          RR(:)=-99
                VIS=-99
                TMIN=-99
                TMAX=-99
                GWIND1=-99
                GWIND2=-99
                XWIND2=-99

          found_any = .false.
          do j=12,ksup(5)

             if( values(j) .lt. 1.e+38_jprb ) then

                 if( ntdexp(j) .eq. 11011 ) then
                     found_any = .true.
                     DD = values(j)
                 endif

                 if( ntdexp(j) .eq. 11012 ) then
                     found_any = .true.
                     FF = values(j)
                 endif

                 if( ntdexp(j) .eq. 12004 ) then
                     found_any = .true.
                     TT = values(j)
                 endif

                 if( ntdexp(j) .eq. 12006 ) then
                     found_any = .true.
                     TD = values(j)
                 endif

                 if( ntdexp(j) .eq. 10051 ) then
                     found_any = .true.
                     PP = values(j)/100._jprb
                 endif

                 if( ntdexp(j) .eq. 10004 ) then
                     found_any = .true.
                     PS = values(j)/100._jprb
                 endif

                 if( ntdexp(j) .eq. 20010 ) then
                     found_any = .true.
                     Ntotal = values(j)/12.5_jprb
                 endif

                 if( ntdexp(j) .eq. 20001 ) then
                     found_any = .true.
                     VIS = values(j)
                 endif

                 if( ntdexp(j) .eq. 13019 ) then
                     found_any = .true.
                     rr(1) = values(j)
                 end if

                 if( ntdexp(j) .eq. 13020 ) then
                     found_any = .true.
                     rr(2) = values(j)
                 end if

                 if( ntdexp(j) .eq. 13021 ) then
                     found_any = .true.
                     rr(3) = values(j)
                 end if

                 if( ntdexp(j) .eq. 13022 .and.
     x               mod(hour,12) .eq. 6 ) then
                     found_any = .true.
                     rr(4) = values(j)
                 end if

                 if( ntdexp(j) .eq. 13023 ) then
                     found_any = .true.
                     rr(5) = values(j)
                 end if

c Maximum temperature latest 12 hours

                 if( ntdexp(j) .eq. 12014 ) then
                     found_any = .true.
                     TMAX = values(j)
                 end if

c Minimum temperature latest 12 hours

                 if( ntdexp(j) .eq. 12015 ) then
                     found_any = .true.
                     TMIN = values(j)
                 end if

c highest wind gust speed during the latest 10 minutes

                 if( ntdexp(j) .eq. 11233 ) then
                     found_any = .true.
                     GWIND1 = values(j)
                 end if

C maximum wind gust speed

                 if( ntdexp(j) .eq. 11041 ) then
                     found_any = .true.
                     GWIND2 = values(j)
                 end if

C maximum 10 meter mean wind speed

                 if( ntdexp(j) .eq. 11230 ) then
                     found_any = .true.
                     XWIND2 = values(j)
                 end if

             end if

          end do

          if ( found_any ) then

             i_bl = nint(values(1))
             i_nr = nint(values(2))
               stnr_s(j_stn) = 1000*i_bl + i_nr
                lat_s(j_stn) = values(9) 
                lon_s(j_stn) = values(10) 
             height_s(j_stn) = values(11) 

            if ( .false. ) then
               write(6,*)'SECOND WMO:',stnr_s(j_stn)
               write(6,*)'DATE:',values(4:6)
               write(6,*)'TIME:',values(7:8)
               write(6,*)'LAT,LON:',values(9:10)
               write(6,*)'HEIGHT',values(11)
               write(6,*)'VAL',TT,TD,FF
            endif

                  difftime_s(j_stn)  = difftime
            stn_s_ind(stnr_s(j_stn)) = j_stn

            if( Ntotal .ne. -99 ) nn_s(j_stn) = Ntotal
            if( DD .ne. -99  ) dd_s(j_stn) = DD
            if( FF .ne. -99  ) ff_s(j_stn) = FF
            if( TT .ne. -99  ) tt_s(j_stn) = TT
            if( TD .ne. -99  ) td_s(j_stn) = TD
            if( PP .ne. -99  ) pp_s(j_stn) = PP
            if( PS .ne. -99  ) ps_s(j_stn) = PS

            do i=1,5
             if( RR(i) .ge. 0.0_jprb ) THEN
              rr_s(i,j_stn) = RR(i)
             endif
            enddo

            if( VIS .ne. -99 ) vis_s(j_stn) = VIS

            if( TMIN .ne. -99 ) tm_s (j_stn) = TMIN
            if( TMAX .ne. -99 ) tx_s(j_stn)  = TMAX
            if( GWIND1 .ne. -99)gw_s(j_stn)  = GWIND1
            if( GWIND2 .ne. -99)gm_s (j_stn) = GWIND2
            if( XWIND2 .ne. -99)wx_s (j_stn) = XWIND2
 
            if ( .not. is_an_update ) then
               n_s_found = n_s_found + 1
            endif

        endif
       
      endif

c-------------------------------------2-----------------------------------------
c Extract reported values from TEMP report

         if( ltemp ) then
            n_t_found = n_t_found + 1
            i_bl = nint(values(1))
            i_nr = nint(values(2))
              stnr_t(j_stn) = 1000*i_bl + i_nr

            if ( values(10) .ge. -90 .and. values(10) .le. 90 ) then  
               lat_t(j_stn) = values(10) 
            else
               lat_t(j_stn) = -99._jprb 
            endif

            if ( values(11) .ge. -180 .and. values(10) .le. 180 ) then  
               lon_t(j_stn) = values(11) 
            else
               lon_t(j_stn) = -99._jprb 
            endif

            if ( values(12) .ge. -200 .and. 
     x           values(12) .le. 9000 ) then  
              height_t(j_stn) = values(12) 
            else
              height_t(j_stn) = -99._jprb 
            endif

               nlev_obs = values(20)
               
               do jlev=1,nlev_obs
                  pres = -99
                  fi   = -99
                  tt   = -99
                  td   = -99
                  dd   = -99
                  ff   = -99
                  do j=21+(jlev-1)*7,21+jlev*7-1
                    if( ntdexp(j).eq. 7004 ) pres = values(j)*0.01_jprb
                    if( ntdexp(j) .eq. 10003 ) fi   = values(j)
                    if( ntdexp(j) .eq. 12001 ) tt   = values(j)
                    if( ntdexp(j) .eq. 12003 ) td   = values(j)
                    if( ntdexp(j) .eq. 11001 ) dd   = values(j)
                    if( ntdexp(j) .eq. 11002 ) ff   = values(j)
                  end do
                  do j=1,nlev_t
                     if( abs(pres_t(j)-pres).lt.zeps ) then
                        if( fi .lt. 1.e+38_jprb .and. 
     x                      abs(fi+99) .gt. 0.1_jprb ) 
     x                          fi_t(j,j_stn) = fi/gravit
c                       Remove stations with erroneous 1000hPa height
                        if( abs(pres_t(j)-1000._jprb).lt.zeps .and.
     x                  fi_t(j,j_stn) .gt. 300._jprb )
     x                  fi_t(j,j_stn) = -99._jprb
                        if( tt .lt. 1.e+38_jprb ) tt_t(j,j_stn) = tt
                        if( td .lt. 1.e+38_jprb ) td_t(j,j_stn) = td
                        if( dd .lt. 1.e+38_jprb ) dd_t(j,j_stn) = dd
                        if( ff .lt. 1.e+38_jprb ) ff_t(j,j_stn) = ff
                     end if
                  end do

               end do

               difftime_t(j_stn)  = difftime
            stn_t_ind(stnr_t(j_stn)) = j_stn

         end if

c-------------------------------------------------------------------------------

c End loop over BUFR records

      end do read_loop

c-------------------------------------------------------------------------------

c Wrong termination

      write(6,*)' stupid programmer of subroutine verobs!!!!!!!!!!!!'

      stop

      end
