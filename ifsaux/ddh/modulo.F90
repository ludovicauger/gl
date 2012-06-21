function zmodyx(px,py,pz)
! --------------------------------------------------------------
! **** *zmodyx* amène px dans l'intervalle [py,pz[ modulo (pz-py).
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   96-11, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! i.e.zmodyx sera le réel tel que
! py <= zmodyx < pz, et px-zmodyx=k*(pz-py.)
! --------------------------------------------------------------
real zmodyx
zmodyx=px-(pz-py)*real(nint((px-py)/(pz-py)-0.5))
end
function zmodulo(px,py)
! --------------------------------------------------------------
! **** *zmodulo* fonction modulo périodique sur l'ensemble des reels.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   96-11, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
real zmodulo
zmodulo=py*(px/py-real(nint(px/py-0.5)))
end
