	!                                                                         
	! Dimensions maximales des donnees de fichiers de DDH.                    
	!                                                                         
	integer, parameter :: jplev=80 ! nombre maximal de niveaux de variables.
	integer, parameter :: jplev2=jplev+1 ! nombre maximal de niveaux de flux.
	integer, parameter :: jpdom=420 ! nombre maximal de domaines.
	integer, parameter :: jpnomct=300 ! nombre de champs maxi au sein d'un fichier DDH-LFP.
	integer, parameter :: jpnomcl=jpdom*jpnomct ! nombre de champs maxi au sein d'un fichier DDH-LFI.
	integer, parameter :: jparg=80 ! nombre max. d'arguments sur la ligne de commande.
	integer, parameter :: jpprod=jplev2*jpdom ! dimension maxi du tableau unidim. total.
	integer, parameter :: jpdoc=11 ! longueur des articles de documentation des domaines.
	integer, parameter :: jpsol=50 ! longueur maxi d'un tableau de champs sol.
	integer, parameter :: jpsolt=jpsol*jpdom ! longueur maxi d'un tableau unidim. de champs so
	integer, parameter :: jpprecint=4 ! precision des entiers en octets.
	integer, parameter :: jpprecree=4 ! precision des reels en octets.
