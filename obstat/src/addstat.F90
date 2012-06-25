subroutine addstat(jd,ityp,ipar,iins)

!
!    DESCRIPTION
!    -----------
!    Check and add stat blocks for data not specified in stat.ref (if lalldata=.t.)
!
!    INTERFACE
!    ---------
!      call addstat(jd,ityp,ipar,iins)
!        where  jd      =    observation index
!               itype   =    observation code type
!               ipar    =    variable number
!               iins    =    instrument ID (obstat format)
!
!    EXTERNALS
!    ---------
!
!
!    MODIFICATION
!    ------------
!
!     M. DAHOUI           ECMWF          2009/10        *Original*
use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none

integer, intent(inout) :: jd,ityp,ipar,iins
integer :: jj, js, jl, istream, ik, jk, idx, jsdef, nbr_statbl_from_templ
integer :: statbl_from_templ(10)     ! Max of 10
integer, allocatable :: flags(:), items(:), surfs(:)
logical ltypok,lparok,linstok,lstreamok,linclude,laddstat,ldef,lreport

laddstat=.true.

ldef=.false.
nbr_statbl_from_templ=0
loopstat: do js=1, insdef

  linclude=.false.
  linstok=.false.
  ltypok=.false.
  lparok=.false.
  lstreamok=.true.

! locate user's defaults (looking for instrument 77777)
  if (sta(js)%instrum(1) == 77777) then
    ldef=.true. 
    jsdef=js
    nbr_statbl_from_templ=nbr_statbl_from_templ+1
    statbl_from_templ(nbr_statbl_from_templ)=js
  endif



  if (.not.ltypok) then
    if (sta(js)%typ(1)==999.) then
      ltypok=.true.
    else
      type_loop1:do jj=1,sta(js)%nbtyp
        if (ityp==sta(js)%typ(jj)) then
          ltypok=.true.
          exit type_loop1
        endif
      enddo type_loop1
    endif
  endif

  if (.not.lparok) then
    if (sta(js)%par(1)==999.) then
      lparok=.true.
    else
      param_loop1:do jj=1,sta(js)%nbpar
        if (ipar==sta(js)%par(jj)) then
          lparok=.true.
          exit param_loop1
        endif
      enddo param_loop1
    endif
  endif
  do jl=1,size(iparcode,dim=1)
    if ((ipar .eq. iparcode(jl,2)) .and. (iparcode(jl,1) .gt. 0)) linclude=.true.
  enddo

  if (.not.linstok) then
    if ( ireporttype == nindef ) then
      if (sta(js)%instrum(1)==999) then
        linstok=.true.
      else
        instr_loop1:do jj=1,sta(js)%nbins
          if (iins==sta(js)%instrum(jj)) then
             linstok=.true.
             exit instr_loop1
          endif
        enddo instr_loop1
      endif
    else
      instr_loop2:do jj=1,sta(js)%nbins
        if (iins==sta(js)%reportype(jj)) then
           linstok=.true.
           exit instr_loop2
        endif
      enddo instr_loop2
      if ((.not.linstok .and. .not.any(iireporttype==iins)) .or. iins == nindef) then
         linclude=.false. !skip this report if the reporttype is not defined
      endif
    endif
  endif

  if (.not.lstreamok) then
    if (sta(js)%nbstreams==0) then
      lstreamok=.true.
    elseif ( mfbk(jd,idatastream) == nindef) then
      lstreamok=.true.
      sta(js)%nbstreams=0
    else
      lstreamok=.false.
      istream=mfbk(jd,idatastream)
      stream_loop1:do jj=1,sta(js)%nbstreams
        if (istream==sta(js)%streams(jj)) lstreamok=.true.
      enddo stream_loop1
    endif
  endif

   if (lparok .and. ltypok .and. linstok .and. lstreamok) then
      laddstat=.false.
      exit loopstat
   endif

enddo loopstat

if ((cobsformat=='ODB' .and. any(ityp==(/88,89,88,90/))) .or.&
    (cobsformat=='BUFR' .and. any(ityp==(/82,83,84,85,86,87/)))) then
  if (ipar == 2 .or. ipar == 111 .or. ipar == 112) linclude=.false.
endif
if (cobsformat=='ODB' .and. iins == 99999) linclude=.false.

if (linclude .and. laddstat) then

 do idx=1, nbr_statbl_from_templ
 jsdef=statbl_from_templ(idx)

   insdef=insdef+1

   sta(insdef)%scatwrite='n'  ! secure default
   print *, "New stat block being defined:", insdef,ipar,ityp,iins
   write(sta(insdef)%comment,'(A,I6.6)')  'New stat block',iins

   allocate(sta(insdef)%instrum(1))
   sta(insdef)%instrum(1)=iins
   sta(insdef)%satellite=999
   sta(insdef)%sensor=999
   if ( allocated(iireporttype) ) then
     allocate(sta(insdef)%reportype(1))
     loopreport:do jk=1, size(iireporttype)
        if (iins==iireporttype(jk)) then
           sta(insdef)%reportype(1)=iireporttype(jk)
           sta(insdef)%sensor=reporttype_sensor(jk)
           sta(insdef)%satellite=reporttype_satid(jk)
           exit loopreport
        endif
     enddo loopreport
   else
     sta(insdef)%satellite=sta(insdef)%instrum(1)
     sta(insdef)%sensor=sta(insdef)%instrum(1)
     call defsensor(insdef,sta(insdef)%satellite,sta(insdef)%sensor,sta(insdef)%typ(1))
   endif

   if (ldef) then   ! use defaults as specified by the user
     sta(insdef)%kind=sta(jsdef)%kind

     if (sta(insdef)%kind .ne. 8) lalarm=.false.   !the alarm option requires low gridded statistics

     sta(insdef)%areatag=sta(jsdef)%areatag
     sta(insdef)%north=sta(jsdef)%north
     sta(insdef)%south=sta(jsdef)%south
     sta(insdef)%east=sta(jsdef)%east
     sta(insdef)%west=sta(jsdef)%west

     if (sta(insdef)%kind==8) then
       sta(insdef)%highresgrib=sta(jsdef)%highresgrib
       sta(insdef)%lowresgrib=sta(jsdef)%lowresgrib
       if (lalarm) sta(insdef)%lowresgrib='y'
       sta(insdef)%solartimegrib=sta(jsdef)%solartimegrib
       sta(insdef)%fovgrib=sta(jsdef)%fovgrib
       sta(insdef)%orbitstat=sta(jsdef)%orbitstat
       sta(insdef)%gridtyp=sta(jsdef)%gridtyp
       sta(insdef)%resol=sta(jsdef)%resol
       sta(insdef)%zhlat=sta(jsdef)%zhlat
       sta(insdef)%zhlon=sta(jsdef)%zhlon 
       sta(insdef)%west=sta(jsdef)%west

       sta(insdef)%nbsurf=sta(jsdef)%nbsurf
       allocate(sta(insdef)%surfs(sta(insdef)%nbsurf))
       do jl=1, sta(jsdef)%nbsurf
         sta(insdef)%surfs(jl)=sta(jsdef)%surfs(jl)
         if (sta(insdef)%surfs(jl) == 4 ) sta(insdef)%surf_idx_all=jl
       enddo

       sta(insdef)%scatwrite=sta(jsdef)%scatwrite
       if ( sta(jsdef)%scatwrite == 'y') then
          sta(insdef)%nbscateritems=sta(jsdef)%nbscateritems
          allocate(sta(insdef)%scatitemx(sta(insdef)%nbscateritems))
          allocate(sta(insdef)%scatitemy(sta(insdef)%nbscateritems))
          sta(insdef)%scatitemx(:)=sta(jsdef)%scatitemx(:)
          sta(insdef)%scatitemy(:)=sta(jsdef)%scatitemy(:)
          sta(insdef)%nbscatareas=sta(jsdef)%nbscatareas
          allocate(sta(insdef)%scatareas(sta(insdef)%nbscatareas))
          sta(insdef)%scatareas(:)=sta(jsdef)%scatareas(:)
          allocate(sta(insdef)%scat_bin_x(sta(jsdef)%nbbin,3,sta(insdef)%nbscateritems))
          allocate(sta(insdef)%scat_bin_y(sta(jsdef)%nbbin,3,sta(insdef)%nbscateritems))
          sta(insdef)%scat_bin_x(:,:,:)=sta(jsdef)%scat_bin_x(:,:,:)
          sta(insdef)%scat_bin_y(:,:,:)=sta(jsdef)%scat_bin_y(:,:,:)

          allocate(sta(insdef)%scatnorth(sta(insdef)%nbscatareas))   ! list of areas
          allocate(sta(insdef)%scatsouth(sta(insdef)%nbscatareas))   ! list of areas
          allocate(sta(insdef)%scateast(sta(insdef)%nbscatareas))   ! list of areas
          allocate(sta(insdef)%scatwest(sta(insdef)%nbscatareas))   ! list of areas
          sta(insdef)%scatnorth(:)=sta(jsdef)%scatnorth(:)
          sta(insdef)%scatsouth(:)=sta(jsdef)%scatsouth(:)
          sta(insdef)%scateast(:)=sta(jsdef)%scateast(:)
          sta(insdef)%scatwest(:)=sta(jsdef)%scatwest(:)
       endif
     elseif (sta(insdef)%kind==2) then
       sta(insdef)%sizebin=sta(jsdef)%sizebin
     endif

     sta(insdef)%nbflag=sta(jsdef)%nbflag
     if (lalarm .and. .not.(any(sta(jsdef)%flagsel==1))) sta(insdef)%nbflag=sta(jsdef)%nbflag+1
     
     allocate(sta(insdef)%flagsel(sta(insdef)%nbflag))
     do jl=1, sta(jsdef)%nbflag
       sta(insdef)%flagsel(jl)=sta(jsdef)%flagsel(jl)
     enddo

     if (lalarm .and. .not.(any(sta(jsdef)%flagsel==1))) sta(insdef)%flagsel(sta(insdef)%nbflag)=1
     
     if (any(ityp==(/250/))) then
       sta(insdef)%nbitm=4
       allocate(sta(insdef)%itm(sta(insdef)%nbitm))
       sta(insdef)%itm(1)=56
       sta(insdef)%itm(2)=35
       sta(insdef)%itm(3)=32
       sta(insdef)%itm(4)=52
     else
       sta(insdef)%nbitm=sta(jsdef)%nbitm
       if (lalarm) then
         if (any(ityp==(/88,89,88,90/))) then
           if (.not.any(sta(jsdef)%itm==6) .and. .not.any(sta(jsdef)%itm==9)) then 
             sta(insdef)%nbitm=sta(jsdef)%nbitm+2
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
             sta(insdef)%itm(sta(insdef)%nbitm-1)=9
             sta(insdef)%itm(sta(insdef)%nbitm)=6
           elseif (.not.any(sta(jsdef)%itm==6)) then
             sta(insdef)%nbitm=sta(jsdef)%nbitm+1
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
             sta(insdef)%itm(sta(insdef)%nbitm)=6
           elseif (.not.any(sta(jsdef)%itm==9)) then
             sta(insdef)%nbitm=sta(jsdef)%nbitm+1
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
             sta(insdef)%itm(sta(insdef)%nbitm)=9
           else
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
           endif
           do jl=1, sta(jsdef)%nbitm
             sta(insdef)%itm(jl)=sta(jsdef)%itm(jl) 
           enddo
         else
           if (.not.any(sta(jsdef)%itm==9)) then
             sta(insdef)%nbitm=sta(jsdef)%nbitm+1
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
             sta(insdef)%itm(sta(insdef)%nbitm)=9
           else
             allocate(sta(insdef)%itm(sta(insdef)%nbitm))
           endif
           do jl=1, sta(jsdef)%nbitm
             sta(insdef)%itm(jl)=sta(jsdef)%itm(jl) 
           enddo
         endif
       else
         allocate(sta(insdef)%itm(sta(insdef)%nbitm))
         do jl=1, sta(insdef)%nbitm
           sta(insdef)%itm(jl)=sta(jsdef)%itm(jl) 
         enddo
       endif
     endif
     sta(insdef)%tslot=sta(jsdef)%tslot
     sta(insdef)%nbr_tslot=sta(jsdef)%nbr_tslot
     allocate(sta(insdef)%times(sta(insdef)%nbr_tslot))
     sta(insdef)%times(:)=sta(jsdef)%times(:)
   else
!  By default, new defined stat blocks are producing gridded statistics
     sta(insdef)%kind=8
     sta(insdef)%highresgrib='y'
     sta(insdef)%lowresgrib='y'
     sta(insdef)%solartimegrib='n'
     sta(insdef)%fovgrib='n'
     sta(insdef)%orbitstat='n'
     sta(insdef)%gridtyp='REGULAR'
     sta(insdef)%resol=1.5
     sta(insdef)%zhlat=2.5
     sta(insdef)%zhlon=360.
     sta(insdef)%areatag='Globe'
     sta(insdef)%north=rindef
     sta(insdef)%south=rindef
     sta(insdef)%east=rindef
     sta(insdef)%west=rindef

     sta(insdef)%nbflag=1
     allocate(sta(insdef)%flagsel(1))
     sta(insdef)%flagsel(1)=5

     sta(insdef)%nbsurf=1 
     allocate( sta(insdef)%surfs(sta(insdef)%nbsurf) )
     sta(insdef)%surfs(1)=4  ! The default is all surface types
     sta(insdef)%surf_idx_all=1

     if (ifcsens_item /= nindef) then
       if (any(ityp==(/250/))) then
         sta(insdef)%nbitm=4
         allocate(sta(insdef)%itm(sta(insdef)%nbitm))
         sta(insdef)%itm(1)=56
         sta(insdef)%itm(2)=35
         sta(insdef)%itm(3)=32
         sta(insdef)%itm(4)=52
       else
         sta(insdef)%nbitm=5
         if (lalarm .and. any(ityp==(/88,89,88,90/))) sta(insdef)%nbitm=6
         allocate(sta(insdef)%itm(sta(insdef)%nbitm))
         sta(insdef)%itm(1)=8
         sta(insdef)%itm(2)=9
         sta(insdef)%itm(3)=10
         sta(insdef)%itm(4)=18
         sta(insdef)%itm(5)=52
         if (lalarm .and. any(ityp==(/88,89,88,90/))) sta(insdef)%itm(6)=6
       endif 
     else
       if (any(ityp==(/250/))) then
         sta(insdef)%nbitm=3
         allocate(sta(insdef)%itm(sta(insdef)%nbitm))
         sta(insdef)%itm(1)=56
         sta(insdef)%itm(2)=35
         sta(insdef)%itm(3)=32
       else
         sta(insdef)%nbitm=4
         if (lalarm .and. any(ityp==(/88,89,88,90/))) sta(insdef)%nbitm=5
         allocate(sta(insdef)%itm(sta(insdef)%nbitm))
         sta(insdef)%itm(1)=8
         sta(insdef)%itm(2)=9
         sta(insdef)%itm(3)=10
         sta(insdef)%itm(4)=18
         if (lalarm .and. any(ityp==(/88,89,88,90/))) sta(insdef)%itm(5)=6
       endif
     endif
     sta(insdef)%tslot=12
     sta(insdef)%nbr_tslot=1
     allocate(sta(insdef)%times(1))
     sta(insdef)%times(1)=idatecycle
   endif
   sta(insdef)%areanumber=0


   sta(insdef)%llpress=.false.
   sta(insdef)%odswrite='n'

   sta(insdef)%ispeed=.false.
   sta(insdef)%idirec=.false.
   sta(insdef)%isvect=.false.
   sta(insdef)%irhum=.false.

   if (any(ityp==(/88,89,88,90/))) then
     sta(insdef)%nbpar=2
     allocate(sta(insdef)%par(2))
     sta(insdef)%par(1)=3
     sta(insdef)%par(2)=4
     sta(insdef)%ispeed=.true.
     sta(insdef)%idirec=.false.
     sta(insdef)%isvect=.false.
   elseif ((cobsformat=='ODB' .and. any(ityp==(/122,139,301,302/)))&
      .or.(cobsformat=='BUFR' .and. any(ityp==(/122,139,137,302/)))) then
     sta(insdef)%nbpar=2
     allocate(sta(insdef)%par(2))
     sta(insdef)%par(1)=125
     sta(insdef)%par(2)=124
     sta(insdef)%ispeed=.true.
     sta(insdef)%idirec=.false.
     sta(insdef)%isvect=.false.
   elseif ((cobsformat=='ODB' .and. &
       any(ityp==(/11,14,21,22,24,23,15,140,35,36,135,39,40,37/))) .or.&
      (cobsformat=='BUFR' .and. any(ityp==(/1,3,11,9,13,19,140,101,102,103,104,105,106/)))) then
     sta(insdef)%nbpar=1
     allocate(sta(insdef)%par(1))
     sta(insdef)%par(1)=ipar
   else
     sta(insdef)%nbpar=1
     allocate(sta(insdef)%par(1))
     sta(insdef)%par(1)=ipar
   endif

   sta(insdef)%nbtyp=1
   sta(insdef)%nbbufrtyp=1
   allocate(sta(insdef)%typ(1))
   allocate(sta(insdef)%bufrtyp(1))
   allocate(sta(insdef)%bufrpar(sta(insdef)%nbpar))

   sta(insdef)%typ(1)=ityp
   do jl=1,size(isubtypcode,dim=1)
     if (sta(insdef)%typ(1) .eq. isubtypcode(jl,2)) then
        sta(insdef)%typnam=csubtyptyp(jl)
        sta(insdef)%bufrtyp(1)=isubtypcode(jl,1)
     endif
   enddo

   do jl=1,size(iparcode,dim=1)
     do ik=1, sta(insdef)%nbpar
       if (sta(insdef)%par(ik) .eq. iparcode(jl,2)) then
          sta(insdef)%varnam(ik)=cpartag(jl)
          sta(insdef)%bufrpar(ik)=iparcode(jl,1)
       endif
     enddo
   enddo

   sta(insdef)%nbbin=1
   sta(insdef)%nbins=1
   sta(insdef)%nbstreams=0
   if ( sta(insdef)%instrum(1) /= 99999 ) then
     if ((cobsformat=='ODB' .and. any(ityp==(/88,89,88,90/))) .or. &
        (cobsformat=='BUFR' .and. any(ityp==(/82,83,84,85,86,87/)))) then
         sta(insdef)%nbbin=3
         sta(insdef)%llpress=.true.
         allocate(sta(insdef)%pres_t(3))
         allocate(sta(insdef)%pres_b(3))
         sta(insdef)%pres_t(1)=0.
         sta(insdef)%pres_t(2)=40000.
         sta(insdef)%pres_t(3)=55000.
         sta(insdef)%pres_b(1)=40000.
         sta(insdef)%pres_b(2)=55000.
         sta(insdef)%pres_b(3)=110000.
     elseif  ((cobsformat=='ODB' .and. any(ityp==(/35,36,37,39,40,135/))) .or.&
           (cobsformat=='BUFR' .and. any(ityp==(/101,102,103,104,105,106/)))) then
         sta(insdef)%nbbin=0
     elseif  ((cobsformat=='ODB' .and. any(ityp==(/206/))) .or.&
           (cobsformat=='BUFR' .and. any(ityp==(/206/)))) then
        sta(insdef)%nbbin=1
        select case (sta(insdef)%sensor)
         case(624)
           sta(insdef)%nbbin=6
         case(090)
           sta(insdef)%nbbin=7
         case(220)
           sta(insdef)%nbbin=1
         case(394)
           sta(insdef)%nbbin=6
         case(387)
           sta(insdef)%nbbin=17
         case(170)
           sta(insdef)%nbbin=16
         case(172,161)
           sta(insdef)%nbbin=16
        end select
     else
!    nbbin defined for known instruments to optimise the computation time
       select case (sta(insdef)%sensor)
         case(0)
           sta(insdef)%nbbin=20
         case(3)
           sta(insdef)%nbbin=15
         case(4,15)
           sta(insdef)%nbbin=5
         case(11)
           sta(insdef)%nbbin=327
         case(16)
           sta(insdef)%nbbin=373
         case(102,202)
           sta(insdef)%nbbin=50
         case(6)
           sta(insdef)%nbbin=7
         case(9)
           sta(insdef)%nbbin=9
         case(17)
           sta(insdef)%nbbin=12
         case(10)
           sta(insdef)%nbbin=24
         case(41)
           sta(insdef)%nbbin=5
         case(40)
           sta(insdef)%nbbin=4
         case(30)
           sta(insdef)%nbbin=16
         case(56,55,211)
           sta(insdef)%nbbin=8
         case(171,172,256,257,54,24,20,22)
           sta(insdef)%nbbin=4
       end select
     endif
   elseif  ((cobsformat=='ODB' .and. any(ityp==(/187,32,33,34,35,36,135,39,40,37,134,131,132,141,144,145,41/))).or.&
          (cobsformat=='BUFR' .and. any(ityp==(/187,91,92,95,101,102,103,104,105,106,96,142,144,145/)))) then
      sta(insdef)%nbbin=0
   else
      sta(insdef)%nbbin=1
   endif

   if (sta(insdef)%kind==2) sta(insdef)%nbbin=sta(jsdef)%nbbin

   sta(insdef)%nbchannels=0
   allocate(sta(insdef)%channel(sta(insdef)%nbbin))
   sta(insdef)%channel(:)=.true.
   sta(insdef)%coorditem=0
   sta(insdef)%nbbin2=0
   sta(insdef)%nbbin3=0
   sta(insdef)%coorditem2=0
   sta(insdef)%coorditem3=0

   sta(insdef)%iswild=.false.
   sta(insdef)%nbbin2=0
   sta(insdef)%nbbin3=0
   sta(insdef)%obsrange=.false.
   sta(insdef)%lowerrange=rindef
   sta(insdef)%upperrange=rindef


   sta(insdef)%vmin=rindef
   sta(insdef)%vmax=+abs(rindef)

   sta(insdef)%qi1limits(1)=0.
   sta(insdef)%qi1limits(2)=100.
   sta(insdef)%qi3limits(1)=0.
   sta(insdef)%qi3limits(2)=100.

   sta(insdef)%pclear(1)=0.
   sta(insdef)%pclear(2)=100.

   sta(insdef)%verifyrs='n'

   
   if (sta(insdef)%kind .ne. 8) then
       call allocsoft(insdef,'sta')
       sta(insdef)%stat(:,:,:,:,idxmin)=zhuge
       sta(insdef)%stat(:,:,:,:,idxmax)=-zhuge
       sta(insdef)%stat(:,:,:,:,idxavg)=0.
       sta(insdef)%stat(:,:,:,:,idxrms)=0.
       sta(insdef)%pop(:,:,:,:)=0
   endif
 enddo
endif

end subroutine addstat
