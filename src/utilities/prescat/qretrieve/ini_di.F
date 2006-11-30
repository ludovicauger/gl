      subroutine ini_di(nwvcr,nbeam,iq_missingbeam,theta,az,di)

      use qtabdata

      integer, intent(in)  :: nwvcr,nbeam,iq_missingbeam(nwvcr)
      real,    intent(in)  :: theta(nwvcr,nbeam), az(nwvcr,nbeam)
      real,    intent(out) :: di(nwsstep,nwvcr)

      real    zcoseno45
      real,   dimension(nwvcr) ::  zfi_11,zfi_12,zfi_21,zfi_22
      integer,dimension(nwvcr) ::  iazi_11,iazi_12,iazi_21,iazi_22
      integer,dimension(nwvcr) ::  ithe1,ithe3
      integer jvel

      zcoseno45 = sqrt(2.)/2.
      where (iq_missingbeam(:).ne.99)

        zfi_11(:) = mod( ( 45.-az(:,2)+36180.) ,360. )-180.
        zfi_12(:) = mod( ( 45.-az(:,4)+36180.) ,360. )-180.
        zfi_21(:) = mod( (315.-az(:,2)+36180.) ,360. )-180.
        zfi_22(:) = mod( (315.-az(:,4)+36180.) ,360. )-180.

        iazi_11(:) = nint((zfi_11(:) - wdmin)/wdstep)+1
        iazi_12(:) = nint((zfi_12(:) - wdmin)/wdstep)+1
        iazi_21(:) = nint((zfi_21(:) - wdmin)/wdstep)+1
        iazi_22(:) = nint((zfi_22(:) - wdmin)/wdstep)+1

!       outer beam, forward of satellite and outer beam, aft of satellite

        ithe1(:) = nint((theta(:,2)-16.)/thetastep)+1
        ithe3(:) = nint((theta(:,4)-16.)/thetastep)+1

      end where

      do jwvc = 1,nwvcr
        if (iq_missingbeam(jwvc).ne.99) then
          do jvel = 1,nwsstep
            di(jvel,jwvc)= (table(jvel,iazi_11(jwvc),ithe1(jwvc),1) +
     &                      table(jvel,iazi_21(jwvc),ithe1(jwvc),1) +
     &                      table(jvel,iazi_12(jwvc),ithe3(jwvc),1) +
     &                      table(jvel,iazi_22(jwvc),ithe3(jwvc),1))*
     &                      0.5*zcoseno45 
          enddo
        endif
      enddo

      end
