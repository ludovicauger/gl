      subroutine gl2ll(kglatno,kglonno,kpe,klolatno,klolonno)

!****   gl2ll  ****  routine to convert from global lat/lon numbers
!                                          to local lat/lon numbers

!       purpose
!       -------

!**     Interface.
!       ----------
!         *call* *gl2ll(...) 

!        Explicit arguments : 
!        --------------------
!                kglatno  - global latitude number  (input)
!                kglonno  - global longitude number  (input)
!                kpe      - PE to whom the point belongs (output)
!                klolatno - local latitude number (output)
!                klolatno - local latitude number (output)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*


!     Modifications.
!     --------------
!         Original   : 96-04-04


      USE YOMMP    , ONLY : NSTA     ,NONL     ,NPTRFRSTLAT,NFRSTLAT ,
     &            NLSTLAT
      USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW

      implicit logical(l)

      integer,intent(in)  :: kglatno, kglonno
      integer,intent(out) :: kpe, klolatno, klolonno

! find first a-set

      iaset=1
      do ja=1,nprgpns
        igloff=nptrfrstlat(ja)
        if(ja.gt.1) then
          if(nlstlat(ja-1).eq.nfrstlat(ja)) then
            ifirst=nlstlat(ja-1)
            if(kglatno.gt.ifirst) then
              iaset=ja
            elseif (kglatno.eq.ifirst) then
              do jb=1,nprgpew
                if(nonl(igloff,jb).gt.0.and.
     &           nsta(igloff,jb).le.kglonno) iaset=ja
              enddo
            endif
          else
            ifirst=nlstlat(ja-1)+1
            if(kglatno.ge.ifirst) iaset=ja
          endif
        endif
      enddo

!  find the b-set

      ibset=-999
      igloff=nptrfrstlat(iaset)
      igl1  =nfrstlat(iaset)
      igl2  =nlstlat(iaset)
      do jgl=igl1,igl2
        if(jgl.eq.kglatno) then
          do jb=1,nprgpew
            ist=nsta(igloff+jgl-igl1,jb)
            iend=nsta(igloff+jgl-igl1,jb)+nonl(igloff+jgl-igl1,jb)-1
            if(kglonno.ge.ist.and.kglonno.le.iend) then
              ibset=jb
              klolonno=kglonno-ist+1
            endif
          enddo
        endif
      enddo

      if(iaset.le.0.or.iaset.gt.nprgpns.or.ibset.le.0
     & .or.ibset.gt.nprgpew) call abor1('gl2ll : error')
      klolatno=kglatno-nfrstlat(iaset)+1

!     find the PE that owns the grid point

      call set2pe(kpe,iaset,ibset,0,0)

      return
      end
           
