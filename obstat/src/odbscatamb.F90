subroutine odbscatamb(podb,kfbkdim,kcols,kindata,pindef)

! Select the 'correct' SCAT ambiguous wind.

use obsdata, only : irtyp, idtyp, idevt, iandp, idsta, irlon, irlat, ireporttype
use globvar, only : iverb, nindef
use bufrcodes

implicit none

integer,      intent(in)    :: kfbkdim,kcols,kindata
real(kind=8), intent(inout) :: podb(kfbkdim,0:kcols)
real,         intent(in)    :: pindef

!     Local variables

integer jj,jl,ii,inum,iminloc,icodetype
integer, parameter :: jpmaxnumwinds=4
integer iposu(jpmaxnumwinds), iposv(jpmaxnumwinds),iu,iv
real zu1,zv1,zu(jpmaxnumwinds),zv(jpmaxnumwinds),zdiffmin,zdiff
real zlatprev,zlonprev,zlat,zlon
logical llnew


zlatprev=-9999.
zlonprev=-9999.
iposu(:)=-9999
iposv(:)=-9999
zu(:)=-9999.
zv(:)=-9999.
llnew=.true.
inum=0

do jj=1,kindata

  if ( irtyp /= nindef ) then
    icodetype=podb(jj,irtyp)
  elseif ( ireporttype /= nindef ) then
   loopreport: do ii=1, size(iireporttype)
    if ( podb(jj,ireporttype) == iireporttype(ii) ) then
      icodetype=reporttype_codetype(ii)
      exit loopreport
    endif
   enddo loopreport
  endif

  ! Set an event to mark the best SCAT ambiguous wind as used, the other as rejected.

  if (icodetype==122.or.icodetype==139.or.icodetype==300.or.icodetype==301.or.icodetype==302) then    ! with type=SCAT
    ! Data is stored 125 foolowed by 124 for scat data.
    ! We handle a set of u/v together
    if  (podb(jj  ,idtyp)==124) cycle 
    if ((podb(jj  ,idtyp)==125).and.(podb(jj+1,idtyp)==124)) then 
      ! Only consider active scat wind data
      if (.not.btest(int(podb(jj  ,idsta)),31-30)) cycle
      zu1=podb(jj  ,iandp)
      zv1=podb(jj+1,iandp)
      if ((zu1.eq.pindef).or.(zv1.eq.pindef)) cycle
      zlat=podb(jj,irlat)
      zlon=podb(jj,irlon)
      if ((zlat.eq.zlatprev .and. zlon.eq.zlonprev .and. inum.lt.jpmaxnumwinds).or.llnew ) then
        llnew=.false.
        zlatprev=zlat
        zlonprev=zlon
        inum=inum+1
        zu(inum)=zu1
        zv(inum)=zv1
        iposu(inum)=jj
        iposv(inum)=jj+1
      else
        llnew=.true.
      endif
      if (llnew) then
        if (inum.eq.0) then
          zu(:)=-9999.
          zv(:)=-9999.
          cycle 
        else
          ! Find wind vector imong the inum at same lat/lon closest to analysis
          zdiffmin=999999. 
          iminloc=0
          do jl=1,inum
            zdiff=zu(jl)*zu(jl)+zv(jl)*zv(jl)
            if (zdiff.lt.zdiffmin) then
              iminloc=jl
              zdiffmin=zdiff
            endif
          enddo
          if (iminloc.eq.0.or.iminloc>jpmaxnumwinds) then
            write(6,*) 'odbscatamb: iminloc, jpmaxnumwinds ',iminloc,jpmaxnumwinds
            call abor1('odbscatamb: Error in distance calc')
          endif
          iu=iposu(iminloc)
          iv=iposv(iminloc)
          ! wind at iminloc is closest to the analysis, i.e. best. Mark it
          if (iverb>2) print*,'select scat wind ',iu,iv,zu(iminloc),zv(iminloc)
          podb(iu,idevt)=real(ibset(int(podb(iu,idevt)),31-10))
          podb(iv,idevt)=real(ibset(int(podb(iv,idevt)),31-10))
          zu(:)=-9999.
          zv(:)=-9999.
          inum=1
          zu(inum)=zu1
          zv(inum)=zv1
          iposu(inum)=jj
          iposv(inum)=jj+1
        endif
      endif
    endif
  endif
enddo
if (inum.gt.0) then

          ! Find wind vector imong the inum at same lat/lon closest to analysis
          zdiffmin=999999. 
          iminloc=0
          do jl=1,inum
            zdiff=zu(jl)*zu(jl)+zv(jl)*zv(jl)
            if (zdiff.lt.zdiffmin) then
              iminloc=jl
              zdiffmin=zdiff
            endif
          enddo
          if (iminloc.eq.0.or.iminloc>jpmaxnumwinds) then
            write(6,*) 'odbscatamb: iminloc, jpmaxnumwinds ',iminloc,jpmaxnumwinds
            call abor1('odbscatamb: Error in distance calc')
          endif
          iu=iposu(iminloc)
          iv=iposv(iminloc)
          ! wind at iminloc is closest to the analysis, i.e. best. Mark it
          if (iverb>2) print*,'select scat wind ',iu,iv,zu(iminloc),zv(iminloc)
          podb(iu,idevt)=real(ibset(int(podb(iu,idevt)),31-10))
          podb(iv,idevt)=real(ibset(int(podb(iv,idevt)),31-10))

endif

end subroutine odbscatamb
 
