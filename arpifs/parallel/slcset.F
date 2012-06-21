      subroutine slcset

!**** *SLCSET * - Routine to initialize parallel environment

!     Purpose.
!     --------
! initialise communication tables and test

!**   Interface.
!     ----------
!        *CALL* *SLCSET *

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,NPRINTLEV,
     &            LRPOLE   ,LTWOTL   ,LOUTPUT  ,LMPDIAG  ,LALLOPR
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,MYSETB   ,NSLPAD   ,
     &            NSTA     ,NONL     ,NFRSTLAT ,NLSTLAT  ,NSLSTA   ,
     &            NSLONL   ,NSLOFF   ,NSLEXT   ,NSLSTLAT ,NSLSTLON ,
     &            NRLSTLAT ,NRLSTLON ,NSENDNUM ,NSLCORE  ,NASLB1   ,
     &            NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,NPTRFLOFF
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDLON    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMSC2   , ONLY : NSLWIDE
      USE YOMLEG   , ONLY : RMU
      USE YOMDYN   , ONLY : NODEC    ,TSTEP    ,VMAX2    ,L2TLAW   ,
     &            L2TLAT
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,RSTRET

      IMPLICIT LOGICAL (L)

      real zlsa(1:ndgenl)
      real zlfa(1:ndgenl)
      real zcos(ndgsag:ndgeng)
      real zsin(ndgsag:ndgeng)

      llp = nprintlev.ge.1 .or. lallopr
      iu = nulout

! iperiod : extra points at start/end of complete latitude to ensure
!           interpolation can be performed correctly

      iperiod=3

      do jn=ndgsal-nslwide,ndgenl+nslwide
        NSLSTA(jn)=-999999999
        NSLONL(jn)=-999999999
        NSLOFF(jn)=-999999999
      enddo

      do jn=1,ndglg
        zsin(jn)=rmu(jn)
        zcos(jn)=sqrt(1.-(rmu(jn)*rmu(jn)))
      enddo
      idgsur=1-ndgsag
      if (lrpole) then
        zsin(0)=1.
        zcos(0)=1.E-12
        zsin(ndglg+1)=-1.
        zcos(ndglg+1)=1.E-12
        do js=2,idgsur
          zcos(1-js)=zcos(js-1)
          zsin(1-js)=zsin(js-1)
          zcos(ndglg+js)=zcos(ndglg+2-js)
          zsin(ndglg+js)=zsin(ndglg+2-js)
        enddo
      else
        do js=1,idgsur
          zcos(1-js)=zcos(js)
          zsin(1-js)=zsin(js)
          zcos(ndglg+js)=zcos(ndglg+1-js)
          zsin(ndglg+js)=zsin(ndglg+1-js)
        enddo
      endif

      do jlat=nfrstlat(myseta),nlstlat(myseta)
        igl=max(-nslwide,jlat-nfrstloff)
        if (nonl(nptrfloff+igl,mysetb).gt.0) then
          iss=nsta(nptrfloff+igl,mysetb)
          iff=iss+nonl(nptrfloff+igl,mysetb)-1
          zlsa(igl)=real(iss-1)/real(nloeng(jlat))
          zlfa(igl)=real(iff-1)/real(nloeng(jlat))
        endif
      enddo

      iptset=0


! Compute the angular distance a particle can travel, taking 
! into account max speed (metres/sec), timestep (secs)
! (distance is between 0. and 2.*rpi)

      if (ltwotl) then
        if (l2tlaw.or.l2tlat.or.(nodec.eq.2)) then
          zltraj=2.
        else
          zltraj=1.
        endif
      else
        zltraj=2.
      endif
      zdist=zltraj*vmax2*tstep*rstret/ra

      ils = max(ndgsag,myfrstactlat-nslwide)-nfrstloff
      ilf = min(ndgeng,mylstactlat +nslwide)-nfrstloff


! loop over my processors lats, -/+ nslwide, but bound by ndgsag,ndgeng

      do jn=ils,ilf

        ials=max(myfrstactlat,jn+nfrstloff-nslwide)-nfrstloff
        ialf=min(mylstactlat ,jn+nfrstloff+nslwide)-nfrstloff

        zmina=1.0
        zmaxa=0.0


! For lat jn, loop -/+ nslwide lats to find max and min angles for
! my core region

        do jgl=ials,ialf
          if( jgl.lt.1 .or. jgl.gt.ndgenl )then
            call abor1(' slcset: invalid local latitude')
          endif
          if (nonl(nptrfloff+jgl,mysetb).gt.0) then
            if (zlsa(jgl).lt.zmina) then
              zmina=zlsa(jgl)
            endif
            if (zlfa(jgl).gt.zmaxa) then
              zmaxa=zlfa(jgl)
            endif
          endif
        enddo


! For lat jn, loop -/+ nslwide lats to find max angular separation
! due to particle travelling zdist (great circle calc) and max angular
! separation for one grid point (for interpolation grid requirements)

        ials = max(ndgsag,jn+nfrstloff-nslwide)-nfrstloff
        ialf = min(ndgeng,jn+nfrstloff+nslwide)-nfrstloff

        z1gpmax=0.0
        zdlmax=0.0

        do jgl=ials,ialf
          ilreal=jgl+nfrstloff
          z1gp=1./real(nloeng(ilreal))
          if( z1gp.gt.z1gpmax )then
            z1gpmax=z1gp
          endif
          zdl=acos(min(1.,max(0.,(cos(zdist)-(zsin(ilreal)*zsin(ilreal))
     &                    )/(zcos(ilreal)*zcos(ilreal)))))/(2.*rpi)
          if( zdl.gt.zdlmax )then
            zdlmax=zdl
          endif
        enddo


! Add 1 grid point for west and east interpolation grid

        zangle=zdlmax+z1gpmax
        zgpts=zangle*real(nloeng(ilreal))

        zmina=zmina-zangle
        zmaxa=zmaxa+zangle

! Find latitude fraction and correct to ensure enough points present 
! for interpolation requirements

! Add 1.0 as 1 was subtracted earlier as part of angular calc
! note ipts will truncate to nearest westerly grid point
! for iptf add further 1.0 to force to nearest easterly grid point
        ibig=1000000
        zbig=ibig
        ilreal=jn+nfrstloff
        ipts=int(zmina*real(nloeng(ilreal))+1.0    +zbig)-ibig
        iptf=int(zmaxa*real(nloeng(ilreal))+1.0+1.0+zbig)-ibig
! In Fortran 90 we can replace above 4 lines by these 2
!       ipts=floor  (zmina*float(nloeng(ilreal))+1.0)
!       iptf=ceiling(zmaxa*float(nloeng(ilreal))+1.0)


! Rotate to other side if mimic lats

        if( ilreal.lt.1 .or. ilreal.gt.ndglg )then
          if( ipts.gt.nloeng(ilreal)/2 )then
            ipts=ipts-nloeng(ilreal)/2
            iptf=iptf-nloeng(ilreal)/2
          else
            ipts=ipts+nloeng(ilreal)/2
            iptf=iptf+nloeng(ilreal)/2
          endif
        endif

! Set NSLSTA and nonl to cover halo plus core area, but never more than
! a whole latitude. Also force whole latitudes for polar latitudes. If
! halo covers whole latitude then modify zangle and zgpts to indicate this
! on output.


! Leave nslpad space either side of start and end points, which
! will be left initialised to a huge number to trap halo problems
! should they occur in the future

        if( iptf-ipts+1.ge.nloeng(ilreal) .or.
     &      (ilreal.le.1+(nslwide-1).or.
     &       ilreal.ge.ndglg-(nslwide-1)) )then
          NSLSTA(jn)=1
          NSLONL(jn)=nloeng(ilreal)
          NSLOFF(jn)=iptset+nslpad+1
          iptset=iptset+nloeng(ilreal)+iperiod+nslpad*2
          zangle=1.0
          zgpts=nloeng(ilreal)
        else
          NSLSTA(jn)=ipts
          NSLONL(jn)=iptf-ipts+1
          NSLOFF(jn)=iptset+nslpad
          iptset=iptset+NSLONL(jn)+nslpad*2
        endif

! optional diagnostic output

        if( loutput.and.lmpdiag )then
          write(nulout,'(" slcset info: lat=",i3," NSLSTA=",i5,
     &      " NSLONL=",i5," NSLOFF=",i8," zdlmax=",f10.5,
     &      " z1gpmax=",f10.5," zangle=",f10.5," zgpts=",f10.5)')
     &      ilreal,NSLSTA(jn),NSLONL(jn),NSLOFF(jn),
     &      zdlmax,z1gpmax,zangle,zgpts
        endif

      ENDDO

! Calculate position of core points in semi-Lagrangian buffer

      irofinc=0
      ilata=1
      igprem=nonl(nptrfloff+ilata,mysetb)

      do jnum=1,ngptot,nproma
        icend=min(jnum-1+nproma,ngptot)
        do jrof=jnum,icend
          if (igprem.eq.0) then
 112        ilata=ilata+1
            igprem=nonl(nptrfloff+ilata,mysetb)
            if (igprem.le.0) go to 112
            irofinc=irofinc+3
          endif
          igprem=igprem-1

          irofinc=nsloff(ilata)+nonl(nptrfloff+ilata,mysetb)-igprem-1+
     &            nsta(nptrfloff+ilata,mysetb)-nslsta(ilata)-jrof
          nslcore(jrof)=irofinc+1+jrof
        enddo
      enddo

! Initialise NSLEXT data structure used by lascaw
! If LMESSP=.F. NSLEXT is defined in susc2.F

      do jn= 1-nslwide,ndgenl+nslwide
        do jl=1-ndlon,ndlon+ndlon
          nslext(jl,jn)=-999999999
        enddo
      enddo
      do jn=nfrstlat(myseta)-nslwide,nlstlat(myseta)+nslwide
        if( jn.ge.-1 .and. jn.le.ndgl+2 )then
          in=jn-nfrstlat(myseta)+1
          do jl=1-ndlon,ndlon+ndlon
            ilon=jl
            if( jn.lt.1 .or. jn.gt.ndglg )then
              ilon=ilon+nloeng(jn)/2
            endif
            ilon=mod(ilon-nslsta(in)+nloeng(jn),nloeng(jn))+1
            if (nslsta(in).eq.1.and.nslonl(in).eq.nloeng(jn).and.
     &          ilon.eq.nloeng(jn)) then
              ilon=0
            endif
            nslext(jl,in)=ilon
            if (loutput.and.lmpdiag) then
              write(nulout,'(" slcset: jn,in,nslext(jl,in)=",
     &          3(2x,i12))') jn,in,nslext(jl,in)
            endif
          enddo
        endif
      enddo

      naslb1=iptset
!          Modify NASLB1 to avoid bad values for bank conflicts
!          choice of '225' is empirical
      if(mod(naslb1,512).eq.0) then
        naslb1=naslb1+225
      else
        naslb1=((naslb1-1)/512 +1 ) * 512 +225
      endif
      write(nulout,'('' NASLB1 = '',I7)') naslb1

      if (nslwide.gt.0) then
        allocate(nslstlat(2*naslb1))
        if(llp)write(iu,9) 'nslstlat ',size(nslstlat ),shape(nslstlat )
        allocate(nslstlon(2*naslb1))
        if(llp)write(iu,9) 'nslstlon ',size(nslstlon ),shape(nslstlon )
        allocate(nrlstlat(naslb1))
        if(llp)write(iu,9) 'nrlstlat ',size(nrlstlat ),shape(nrlstlat )
        allocate(nrlstlon(naslb1))
        if(llp)write(iu,9) 'nrlstlon ',size(nrlstlon ),shape(nrlstlon )
 9      format(1x,'ARRAY ',a10,' ALLOCATED ',8i8)

        call slrset

!       Check that NASLB1 is big enough to contain communication data

        do jroc=1,nproc-1
          irecv=mod(jroc+myproc-1,nproca*nprocb)+1
          insend=nsendnum(irecv+1)-nsendnum(irecv)

          if(nsendnum(irecv+1)-nsendnum(irecv).gt.naslb1) then
            write(nulout,*) ' SLCSET: NASLB1 too small',
     &      nsendnum(irecv+1)-nsendnum(irecv),
     &      ' required, but the value is ',naslb1
            call abor1('SLCSET: NASLB1 too small')
          endif
        enddo

      endif

      return
      end
