subroutine odbscaling(pfbk,kfbkdim,kbfbk,rindef)

!     Rescale ODB variables to they agree with BUFR definitions

use obsdata

! Convert relative humidity from fraction to percentage
implicit none

integer, intent(in) :: kfbkdim,kbfbk
real, intent(inout) :: pfbk(kfbkdim,kbfbk)
real, intent(in)    :: rindef

! Local variables

real zgravity


where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,ifgdp)/=rindef)
  pfbk(:,ifgdp)=pfbk(:,ifgdp)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,iandp)/=rindef)
  pfbk(:,iandp)=pfbk(:,iandp)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,idval)/=rindef)
  pfbk(:,idval)=pfbk(:,idval)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,iober)/=rindef)
  pfbk(:,iober)=pfbk(:,iober)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,ifger)/=rindef)
  pfbk(:,ifger)=pfbk(:,ifger)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,il1dp)/=rindef)
  pfbk(:,il1dp)=pfbk(:,il1dp)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,ih1dp)/=rindef)
  pfbk(:,ih1dp)=pfbk(:,ih1dp)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,il2dp)/=rindef)
  pfbk(:,il2dp)=pfbk(:,il2dp)*100.
end where
where ((pfbk(:,idtyp)==29.or.pfbk(:,idtyp)==58).and.pfbk(:,ibcor)/=rindef)
  pfbk(:,ibcor)=pfbk(:,ibcor)*100.
end where


! Convert geopotential to geopotential metre  ( divide by g)

zgravity=9.8065

where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,ifgdp)/=rindef)
  pfbk(:,ifgdp)=pfbk(:,ifgdp)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,iandp)/=rindef)
  pfbk(:,iandp)=pfbk(:,iandp)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,idval)/=rindef)
  pfbk(:,idval)=pfbk(:,idval)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,iober)/=rindef)
  pfbk(:,iober)=pfbk(:,iober)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,ifger)/=rindef)
  pfbk(:,ifger)=pfbk(:,ifger)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,il1dp)/=rindef)
  pfbk(:,il1dp)=pfbk(:,il1dp)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,ih1dp)/=rindef)
  pfbk(:,ih1dp)=pfbk(:,ih1dp)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,il2dp)/=rindef)
  pfbk(:,il2dp)=pfbk(:,il2dp)/zgravity
end where
where ((pfbk(:,idtyp)==1.or.pfbk(:,idtyp)==57).and.pfbk(:,ibcor)/=rindef)
  pfbk(:,ibcor)=pfbk(:,ibcor)/zgravity
end where

end
