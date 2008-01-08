c Library:ver $RCSfile: verobs.F,v $, $Revision: 3.2 $ 
c checked in by $Author: ksm $ at $Date: 1999/11/03 12:10:18 $ 
c $State: Exp $, $Locker:  $ 
c $Log: verobs.F,v $
c Revision 3.2  1999/11/03 12:10:18  ksm
c KSM: LITTLE_ENDIAN define inserted. Filename length increased.
c
c Revision 3.1  1999/09/21 12:38:07  hirvda
c RCS introduced in hirvda.
c 

C<A NAME="header"> 
      subroutine verobs(lvarqc,luse_list,year,month,day,hour,
     x                  n_dim_s,n_s,stnr_s,
     x                  nn_s,dd_s,ff_s,tt_s,td_s,pp_s,ps_s,
     x                  rr_s,vis_s,lat_s,lon_s,height_s,
     x                  n_dim_t,n_t,nlev_t_max,nlev_t,
     x                  stnr_t,lat_t,lon_t,
     x                  pres_t,fi_t,tt_t,td_t,dd_t,ff_t,
     x                  ierror)
 
      implicit none

c Input and output parameters

      logical lvarqc,luse_list 
      integer year,month,day,hour
      integer    n_dim_s,
     x               n_s,
     x               n_s_found,
     x        stnr_s(n_dim_s)
      real      nn_s(n_dim_s),
     x          dd_s(n_dim_s),
     x          ff_s(n_dim_s),
     x          tt_s(n_dim_s),
     x          td_s(n_dim_s),
     x          pp_s(n_dim_s),
     x          ps_s(n_dim_s),
     x          rr_s(n_dim_s),
     x         vis_s(n_dim_s),
     x         lat_s(n_dim_s),
     x         lon_s(n_dim_s),
     x      height_s(n_dim_s)
      integer    n_dim_t,
     x               n_t,
     x               n_t_found,
     x        nlev_t_max,
     x            nlev_t,
     x        stnr_t(n_dim_t)
      real     pres_t(nlev_t_max),
     x         lat_t(n_dim_t),
     x         lon_t(n_dim_t)
      real       fi_t(nlev_t_max,n_dim_t),
     x           tt_t(nlev_t_max,n_dim_t),
     x           td_t(nlev_t_max,n_dim_t),
     x           dd_t(nlev_t_max,n_dim_t),
     x           ff_t(nlev_t_max,n_dim_t)
      integer ierror

c-------------------------------------------------------------------------------

c Local declarations

      integer stnr

      real Ntotal,DD,FF,TT,TD,PP,PS,RR,FI,VIS,PRES

      character*16 filnam

      character*1 mode

      integer ipoint

      logical readnext

      integer idim,idimc,ilen
      parameter (idim=200000)
      integer ibuf(idim)

      integer jsup,jsec0,jsec1,jsec2,jsec3,jsec4
      parameter (jsup=9,jsec0=3,jsec1=40,jsec2=64,jsec3=4,jsec4=2)
      integer  ksup(jsup),ksec0(jsec0),ksec1(jsec1),ksec2(jsec2),
     x                    ksec3(jsec3),ksec4(jsec4)
      integer kelem
      parameter (kelem=80000)
      character*24 cunits(kelem)
      integer kvals
      parameter (kvals=80000)
      character*80 cvals(kvals)
      real values(kvals)
      character*64 cnames(kvals)

      integer jpelem,iqcfis
      parameter (jpelem=20000)
      integer ntdlst(jpelem),ntdlen,ntdexp(jpelem),ntdexl
      logical lactsyn,l3dvar

      integer i_bl,i_nr,i_hh

      logical skipthis

      integer j,j_stn,j_l,ierr,jlev,nlev_obs

      real zeps,gravit

      logical lsynop,ltemp,found_any
c                                 0 1 2 3 4 5 6 7 8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24
      integer :: timeslot(0:24)=
     x         (/ 0, 0, 0,
     x            6, 6, 6, 6, 6, 6, 
     x           12,12,12,12,12,12, 
     x           18,18,18,18,18,18,
     x                  0, 0, 0, 0/)

c-------------------------------------------------------------------------------

c Initialize constants etc.

c#ifdef PREC32
c     idimc = 4*idim
c#else
      idimc = 8*idim
c#endif

      zeps = 0.001
      gravit = 9.80665
      n_s_found = 0
      n_t_found = 0

c-------------------------------------------------------------------------------

c Open the BUFR file

      write(filnam,'(''ob'',i4,3i2.2)')year,month,day,hour
      mode = 'r'

      WRITE(6,*)'OPEN:',TRIM(filnam)

      call pbopen(ipoint,filnam,mode,ierr)
      if( ierr.ne.0 ) then
         write(6,*)' pbopen error ierr=',ierr
         ierror = -1
         return
         n_s = 0
         n_t = 0
      end if

c-------------------------------------------------------------------------------

c Start Loop over all BUFR file records

      readnext = .true.

      do while ( readnext )

c-------------------------------------------------------------------------------

c Read BUFR record, return if end of file or reading error

         call pbbufr(ipoint,ibuf,idimc,ilen,ierr)
#ifdef LITTLE_ENDIAN
         call swab(ibuf,ilen)
#endif
         if( ierr.eq.-1 ) then
            call pbclose(ipoint,ierr)
            if( ierr.ne.0 ) then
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
            return
         else if( ierr.ne.0 ) then
            write(6,*)' Error in pbbufr ierr=',ierr
            ierror = -1
            return
         end if

c-------------------------------------------------------------------------------

c Decode BUFR section 0-2 and check observation type

         call bus012(ilen,ibuf,ksup,ksec0,ksec1,ksec2,ierr)

         skipthis = .false.

         if( ierr.ne.0 ) then
            write(6,*)' Error in bus012 ierr=',ierr
            skipthis = .true.
         else if( ksec1(6).eq.0 ) then
            lsynop = .true.
            ltemp  = .false.
         else if( ksec1(6).eq.2 .and. ksec1(7).eq.101 ) then
            lsynop = .false.
            ltemp  = .true.
         else
            skipthis = .true.
         end if

c-------------------------------------------------------------------------------

c Decode complete BUFR report

         if( .not.skipthis ) then
     
            call bufrex(ilen,ibuf,ksup,ksec0,ksec1,ksec2,ksec3,ksec4,
     x                  kelem,cnames,cunits,kvals,values,cvals,ierr)
            if( ierr.ne.0 ) then
               write(6,*)' Error in bufrex ierr=',ierr
               skipthis = .true.
            end if

         end if
c-------------------------------------------------------------------------------

c Create expanded descriptors list

         if( .not.skipthis ) then

            call busel(ntdlen,ntdlst,ntdexl,ntdexp,ierr)
            if( ierr.ne.0 ) then
               write(6,*)' Error in busel ierr=',ierr
               skipthis = .true.
            end if

         end if

c-------------------------------------------------------------------------------

c Check station-number and reporting time

         if( .not.skipthis ) then

            i_bl = nint(values(1))
            i_nr = nint(values(2))
            i_hh = nint(values(7))

            stnr = 1000*i_bl + i_nr

            skipthis = .true.
            j_stn = 0

c Create a list of stations found in file
c           if (ltemp ) write(6,*)'TEMP  ',
c    x                  stnr,values(09),values(10),values(11),i_hh
c           if (lsynop) write(6,*)'SYNOP ',
c    x                  stnr,values(09),values(10),values(11),i_hh
 
            if( lsynop .and. i_hh.eq.hour ) then

               if (luse_list) then
                  do j_l=1,n_s
                     if( stnr.eq.stnr_s(j_l) ) then
                        j_stn = j_l
                        skipthis=.false.
                     end if
                  end do
               else
                 j_stn = n_s_found + 1
                 skipthis = .false.
               endif

            else if( ltemp ) then
               if (luse_list) then
                  do j_l=1,n_t
                     if( stnr.eq.stnr_t(j_l) ) then
                        j_stn = j_l
                        skipthis=.false.
                     end if
                  end do
               else
                  j_stn = n_t_found + 1
                  skipthis = .false.
               endif
            end if

         end if

         if ( .false. ) then
               write(6,*)'WMO:',values(1),values(2)
               write(6,*)'TYPE:',values(3)
               write(6,*)'DATE:',values(4:6)
               write(6,*)'TIME:',values(7:8)
               write(6,*)'LAT,LON:',values(9:10)
               write(6,*)'HEIGHT',values(11)
         endif


c-------------------------------------------------------------------------------
         if ( ( year  .ne. NINT(values(4)) .OR.
     &          month .ne. NINT(values(5)) .OR.
     &          day   .ne. NINT(values(6)) ).AND.
     &          lsynop     ) skipthis = .true.
         if ( lsynop .AND. values(11) > 1.0e+6 ) skipthis = .true.
c-------------------------------------------------------------------------------
c Check if SYNOP report from BUFR feedback 3dvar file
c
         if( lvarqc ) then
          if( .not.skipthis .and. lsynop ) then

            lactsyn=.true.
            l3dvar=.false.

            do j=12,ksup(5)
               if( ntdexp(j).eq.235000 .and.
     x             ntdexp(j+1).eq.001031       ) l3dvar=.true.
            enddo    

c Check variational quality control flag for BUFR feedback 3dvar SYNOP
c      ntdexp code 001032 - Generating application
c      values code 62 - 3dvar quality control
c      ntdexp code 33206 - variational quality control weight

            if (l3dvar) then
               iqcfis=0
               do j=1,ksup(5)
                  if ( ntdexp(j).eq.001032 .and.
     x                 values(j).eq.62.          ) then
                     if(ntdexp(j+2).eq.033206.) then
                        iqcfis=nint(values(j+2))
                     endif
                  endif
               enddo
c   
               if (iqcfis.eq.1.or.iqcfis.eq.2) then
                  lactsyn=.true.
               else
                  lactsyn=.false.
               endif
            endif  

          end if
         else
          lactsyn = .true.
         end if

c-------------------------------------------------------------------------------

c Extract reported values from SYNOP report

	 if( .not.skipthis .and. lsynop ) then

		Ntotal=-99
		DD=-99
		FF=-99
		TT=-99
		TD=-99
		PP=-99
		PS=-99.
		RR=-99
                VIS=-99

		found_any = .false.
		do j=12,ksup(5)

		   if( values(j).lt.1.e+38 ) then

			  if( ntdexp(j).eq.11011 ) then
				 found_any = .true.
				 DD = values(j)
			  endif

			  if( ntdexp(j).eq.11012 ) then
				 found_any = .true.
				 FF = values(j)
			  endif

			  if( ntdexp(j).eq.12004 ) then
				 found_any = .true.
				 TT = values(j)
			  endif

			  if( ntdexp(j).eq.12006 ) then
				 found_any = .true.
				 TD = values(j)
			  endif

			  if( ntdexp(j).eq.10051 ) then
				 found_any = .true.
				 PP = values(j)/100.
			  endif

			  if( ntdexp(j).eq.10004 ) then
				 found_any = .true.
				 PS = values(j)/100.
			  endif

			  if( ntdexp(j).eq.20010 ) then
				 found_any = .true.
				 Ntotal = values(j)/12.5
			  endif

			  if( ntdexp(j).eq.20001 ) then
				 found_any = .true.
				 VIS = values(j)
			  endif

			  if( ntdexp(j).eq.13022 .and.
     x                mod(hour,12).eq.6        ) then
				 found_any = .true.
				 RR = values(j)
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
		   write(6,*)'WMO:',stnr_s(j_stn)
               write(6,*)'DATE:',values(4:6)
               write(6,*)'TIME:',values(7:8)
               write(6,*)'LAT,LON:',values(9:10)
               write(6,*)'HEIGHT',values(11)
         endif

            if( Ntotal.ne.-99 ) nn_s(j_stn) = Ntotal
            if( DD.ne.-99 ) dd_s(j_stn) = DD
            if( FF.ne.-99 ) ff_s(j_stn) = FF
            if( TT.ne.-99 ) tt_s(j_stn) = TT
            if( TD.ne.-99 ) td_s(j_stn) = TD
            if( PP.ne.-99 .and. lactsyn ) pp_s(j_stn) = PP
            if( PS.ne.-99 .and. lactsyn ) ps_s(j_stn) = PS
            if( RR.ne.-99 ) rr_s(j_stn) = RR
            if( VIS.ne.-99 ) vis_s(j_stn) = VIS
            n_s_found = n_s_found + 1
            endif
       
         end if

c-------------------------------------------------------------------------------
c Extract reported values from TEMP report

         if( .not.skipthis .and. ltemp ) then
            n_t_found = n_t_found + 1
            i_bl = nint(values(1))
            i_nr = nint(values(2))
              stnr_t(j_stn) = 1000*i_bl + i_nr
               lat_t(j_stn) = values(10) 
               lon_t(j_stn) = values(11) 

               nlev_obs = values(20)
               
               do jlev=1,nlev_obs
                  pres = -99
                  fi   = -99
                  tt   = -99
                  td   = -99
                  dd   = -99
                  ff   = -99
                  do j=21+(jlev-1)*7,21+jlev*7-1
                    if( ntdexp(j).eq. 7004 ) pres = values(j)*0.01
                    if( ntdexp(j).eq.10003 ) fi   = values(j)
                    if( ntdexp(j).eq.12001 ) tt   = values(j)
                    if( ntdexp(j).eq.12003 ) td   = values(j)
                    if( ntdexp(j).eq.11001 ) dd   = values(j)
                    if( ntdexp(j).eq.11002 ) ff   = values(j)
                  end do
                  do j=1,nlev_t
                     if( abs(pres_t(j)-pres).lt.zeps ) then
                        if( fi.lt.1.e+38 .and. abs(fi+99).gt.0.1 ) 
     x                          fi_t(j,j_stn) = fi/gravit
                        if( tt.lt.1.e+38 ) tt_t(j,j_stn) = tt
                        if( td.lt.1.e+38 ) td_t(j,j_stn) = td
                        if( dd.lt.1.e+38 ) dd_t(j,j_stn) = dd
                        if( ff.lt.1.e+38 ) ff_t(j,j_stn) = ff
                     end if
                  end do

               end do

c           end if

         end if

c-------------------------------------------------------------------------------

c End loop over BUFR records

      end do

c-------------------------------------------------------------------------------

c Wrong termination

      write(6,*)' stupid programmer of subroutine verobs!!!!!!!!!!!!'

      stop

      end
