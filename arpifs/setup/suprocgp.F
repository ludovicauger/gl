      subroutine suprocgp

!****   suprocgp  ****  routine to initialize array NUMPROCGP         
!
!       purpose
!       -------
! For each model grid point : compute processor number which treats this point
!
! This subroutine replaces gl2ll(kglatno,kglonno,kpe,klolatno,klolonno)
!
      USE YOMDIM, ONLY : NDGLG
      USE YOMGEM, ONLY : NLOENG, NGPTOTG
      USE YOMMP , ONLY : NUMPROCGP, NSTA, NONL, NPTRFRSTLAT,NFRSTLAT,
     &                   NLSTLAT
      USE YOMCT0, ONLY : NPROCA, NPROCB

      implicit logical(l)

! optimise case with nprocb = 1

      if (nprocb .eq. 1) then
! find only the a-set
      irof = 1
      do kglatno = 1,ndglg
       do kglonno = 1,nloeng(kglatno)
         iaset=1
         do ja=1,nproca
           igloff=nptrfrstlat(ja)
           if(ja.gt.1) then
             if(nlstlat(ja-1).eq.nfrstlat(ja)) then
               ifirst=nlstlat(ja-1)
               if(kglatno.gt.ifirst) then
                 iaset=ja
               elseif (kglatno.eq.ifirst) then
                 if(nonl(igloff,1).gt.0.and.
     &              nsta(igloff,1).le.kglonno) iaset=ja
               endif
             else
               ifirst=nlstlat(ja-1)+1
               if(kglatno.ge.ifirst) iaset=ja
             endif
           endif
         enddo
         numprocgp(irof) = iaset
         irof = irof+1
       enddo
      enddo

! general case if nprocb > 1
      else

! find first a-set
     
      irof = 1
      do kglatno = 1,ndglg
       do kglonno = 1,nloeng(kglatno)

         iaset=1
         do ja=1,nproca
           igloff=nptrfrstlat(ja)
           if(ja.gt.1) then
             if(nlstlat(ja-1).eq.nfrstlat(ja)) then
               ifirst=nlstlat(ja-1)
               if(kglatno.gt.ifirst) then
                 iaset=ja
               elseif (kglatno.eq.ifirst) then
                 do jb=1,nprocb
                   if(nonl(igloff,jb).gt.0.and.
     &              nsta(igloff,jb).le.kglonno) iaset=ja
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
             do jb=1,nprocb
               ist=nsta(igloff+jgl-igl1,jb)
               iend=nsta(igloff+jgl-igl1,jb)+nonl(igloff+jgl-igl1,jb)-1
               if(kglonno.ge.ist.and.kglonno.le.iend) then
                 ibset=jb
                 klolonno=kglonno-ist+1
               endif
             enddo
           endif
         enddo

         if(iaset.le.0.or.iaset.gt.nproca.or.ibset.le.0
     &     .or.ibset.gt.nprocb) call abor1('gl2ll : error')
         klolatno=kglatno-nfrstlat(iaset)+1
         kpe=(ibset-1)*nproca + iaset

         numprocgp(irof) = kpe
         irof = irof+1
       enddo
      enddo

      endif

      return
      end
           
