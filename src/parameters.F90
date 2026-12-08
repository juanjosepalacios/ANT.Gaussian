!**********************************************************
!*********************  ANT.G-3.3.3  **********************
!**********************************************************
!*                                                        *
!*  Copyright (c) by                                      *
!*                                                        *
!*  Juan Jose Palacios (1)                                *
!*  David Jacob (2)                                       *
!*  Maria Soriano (1)                                     *
!*  Wynand Dednam (1)
!*                                                        *
!* (1) Departamento de Fisica de la Materia Condensada    *
!*     Universidad Autonoma de Madrid                     *      
!*     28049 Madrid (SPAIN)                               *
!* (2) Theory Department                                  *
!*     Max-Planck-Institute for Microstructure Physics    *
!*     Halle, 06120 (GERMANY)                             *
!*                                                        *
!**********************************************************
  MODULE parameters
!**********************************************************
!* Module for calculation / evaluation parameters         *
!**********************************************************
  USE preproc, ONLY: MaxAtm
  use constants, only: keyw_len, name_len
#ifdef G03ROOT
    use g03Common, only:  GetNAtoms
#endif
#ifdef G09ROOT
    use g09Common, only:  GetNAtoms
#endif
  IMPLICIT NONE
  SAVE

  ! ****************************
  ! Basic calculation parameters
  ! ****************************

  ! Mixing parameter (0.0 < alpha < 0.1)
  REAL*8 :: alpha = 0.02d0         
  CHARACTER(len=10), PARAMETER ::  alpha_keyw = "ALPHA"     

  ! Pulay parameter (1 < NPulay < 1000)
  INTEGER :: NPulay = 4
  CHARACTER(len=10), PARAMETER ::  NPulay_keyw = "NPULAY"     

  ! Error in total charge
  REAL*8 :: ChargeAcc = 1.0d-2
  REAL*8 :: ChargeA = 1.0d-5    
  CHARACTER(len=10), PARAMETER ::  ChargeAcc_keyw = "CHARGEACC"       

  ! Precision for Fermi level (eV)
  REAL*8 :: FermiAcc = 1.0d-2
  REAL*8 :: FermiA = 1.0d-5
  CHARACTER(len=10), PARAMETER :: FermiAcc_keyw = "FERMIACC"  

  ! Error in numerical integration of density matrix
  REAL*8 :: PAcc
  REAL*8 :: PA = 1.0d-7
  CHARACTER(len=10), PARAMETER ::  PAcc_keyw = "PACC"       

  ! Opt-in adaptive contour quadrature.
  LOGICAL :: AdaptiveQuad = .FALSE.
  CHARACTER(len=10), PARAMETER :: AdaptiveQuad_keyw = "ADAPTQUAD"
  ! Scan device charge around a rejected Brent root before stopping.
  LOGICAL :: QScan = .FALSE.
  CHARACTER(len=10), PARAMETER :: QScan_keyw = "QSCAN"
  ! Brent search for Bethe-lattice bulk Fermi levels; BLSECANT restores
  ! the legacy bisection + secant search.
  LOGICAL :: BLBrent = .TRUE.
  CHARACTER(len=10), PARAMETER :: BLBrent_keyw = "BLBRENT"
  CHARACTER(len=10), PARAMETER :: BLSecant_keyw = "BLSECANT"
  ! Muller -> secant -> bisection device Fermi search; DEVBRENT selects
  ! safeguarded Brent instead.
  LOGICAL :: DevMuller = .TRUE.
  CHARACTER(len=10), PARAMETER :: DevMuller_keyw = "DEVMULLER"
  CHARACTER(len=10), PARAMETER :: DevBrent_keyw = "DEVBRENT"
  ! Work at full accuracy from the beginning.
  LOGICAL :: FullAcc = .FALSE. ; CHARACTER(len=10), PARAMETER :: FullAcc_keyw = "FULLACC"

  ! Maximum number of steps when searching for the Fermi level
  INTEGER :: Max = 15
  CHARACTER(len=10), PARAMETER :: Max_keyw = "MAX"  

  ! Maximum number of integration points defined through 2^(NIP+1) -1 (NIP= 1,2,3,4 ! ...)
  !
  INTEGER :: NIP = 6
  CHARACTER(len=10), PARAMETER :: Nip_keyw = "NIP"  

  ! Bethe lattice self-energy accuracy
  REAL*8 :: SelfAcc = 1.0d-6     
  CHARACTER(len=10), PARAMETER :: SelfAcc_keyw = "SELFACC"  

  ! Parameters for identifying Bethe lattice directions
  REAL*8 :: Small = 0.1
  REAL*8 :: SmallD = 0.1
  CHARACTER(len=10), PARAMETER :: Small_keyw = "SMALL"  
  CHARACTER(len=10), PARAMETER :: SmallD_keyw = "SMALLD"  

  ! Imaginary part
  REAL*8 :: eta = 1.0d-10         
  CHARACTER(len=10), PARAMETER :: eta_keyw = "ETA"
  
  !
  ! Broadening for printing out 1D DOS on real axis
  !
  REAL*8 :: gamma = 0.03
  CHARACTER(len=10), PARAMETER :: gamma_keyw = "GAMMA"
  
  ! -Infty = Lower integration limit for charge integration 
  REAL*8 :: Infty = 10000.0
  CHARACTER(len=10), PARAMETER :: Infty_keyw = "INFTY"
  !
  ! Convergence criterion for iterative solution of Dyson equation for 1D self-energy
  !
  integer :: L1DMaxCyc = 50000
  !
  ! Mixing of consecutive self-energy matrices in iterative solution of Dyson equation in 1D leads
  !
  REAL*8 :: L1DAlpha = 0.75d0
  CHARACTER(len=10), PARAMETER :: L1DAlpha_keyw = "L1DALPHA"
  !
  ! Switch on Bethe lattice electrodes
  logical :: Bethe= .false.
   
  ! Whether to print hamiltonian and overlap information
  ! 0: do not print
  ! 1: print real part only
  ! 2: print as complex matrix
  CHARACTER(len=10), PARAMETER ::  PrintHS_keyw = "PRINTHS"      
  integer :: PRINTHS = 0
   
  ! Number of primitive cells when using 1D electrodes (keep it at this value unless you know what you are doing)                           
  integer :: NPC = 1
  CHARACTER(len=10), PARAMETER :: NPC_keyw = "NPC"       

  ! Number of primitive cells at each end of the cluster that are skipped when the
  ! 1D lead on-site and hopping blocks are extracted (0: use the outermost cell)
  integer :: NPCSkip = 0
  CHARACTER(len=10), PARAMETER :: NPCSkip_keyw = "NPCSKIP"
  ! Drop the NPCSKIP skipped cells at each end from the transmission and attach the 1D
  ! lead self-energies to the cells the leads were read from (transmission only)
  LOGICAL :: DropSkip = .FALSE.
  CHARACTER(len=10), PARAMETER :: DropSkip_keyw = "DROPSKIP"
  ! Shift the 1D leads by the device Fermi level instead of their own (bulk) Fermi level,
  ! so that lead and device on-site energies line up in absolute energy
  LOGICAL :: Align1D = .FALSE.
  CHARACTER(len=10), PARAMETER :: Align1D_keyw = "ALIGN1D"
   
  ! Bethe lattice glue parameter
  REAL*8 :: Glue = 1.0     
  CHARACTER(len=10), PARAMETER :: Glue_keyw = "GLUE"       

  ! Bias voltage (V)
  REAL*8 :: BiasVoltage = 0.00d0
  CHARACTER(len=10), PARAMETER :: Bias_keyw = "BIASVOLT"    

  ! Excess charge
  REAL*8 :: QExcess = 0.00d0     
  CHARACTER(len=10), PARAMETER :: QExcess_keyw = "QEXCESS" 

  ! Convergence before switching on leads
  REAL*8 :: SL = 1.0d-2           
  CHARACTER(len=10), PARAMETER :: SL_keyw = "SL"        

  ! Starting value for Fermi level search (eV)
  REAL*8 :: FermiStart = -5.00d0   
  CHARACTER(len=10), PARAMETER :: FermiStart_keyw = "FERMISTART"

  ! Upper bound on the device Fermi energy in its root search (eV).
  ! EMin/EMax and the spectral-weight check are unaffected.
  REAL*8 :: EFMax = huge(1d0)
  CHARACTER(len=10), PARAMETER :: EFMax_keyw = "EFMAX"

  ! Fixing Fermi energy 
  LOGICAL :: FixEFermi = .FALSE. 
  CHARACTER(len=10), PARAMETER :: FixEFermi_keyw = "FIXEFERMI"

  ! Type of left and right electrode: "BETHE" or "1DLEAD"
  CHARACTER(LEN=10), DIMENSION(2) :: ElType = (/"BETHE","BETHE"/)
  CHARACTER(len=10), DIMENSION(2), PARAMETER :: ElType_keyw = (/"TYPE1","TYPE2"/)

  ! Bethe lattice parameters
  CHARACTER(LEN=20), DIMENSION(2) :: BLPar = (/"Papacon","Papacon"/)
  CHARACTER(len=10), DIMENSION(2), PARAMETER :: BLPar_keyw = (/"BLPAR1","BLPAR2"/)

  ! Keyword to use supplementary density matrix
  LOGICAL :: PFix = .FALSE. 
  CHARACTER(len=10), PARAMETER :: PFix_keyw = "PFIX"
  CHARACTER(len=50) :: densitymatrixx 

  ! Keyword to keep atoms unchanged when using PFIX
  INTEGER :: NFix = 0
  INTEGER, DIMENSION( MaxAtm ) :: IFix = 0
  CHARACTER(len=10), PARAMETER :: NFix_keyw = "NFIX"
  
  ! Keyword to determine the type of overlap in the Bethe lattice basis set
  REAL*8 :: Overlap = -1.0d0           
  CHARACTER(len=10), PARAMETER :: Overlap_keyw = "OVERLAP"

  ! Number of atoms to be connected to Bethe lattice
  CHARACTER(LEN=10), DIMENSION(2), PARAMETER :: NEmbed_keyw = (/"NEMBED1","NEMBED2"/)
  INTEGER, DIMENSION(2) :: NEmbed = (/0,0/)
  ! Atoms per primitive cell for periodic 1D leads; -1 means unspecified.
  CHARACTER(LEN=10), DIMENSION(2), PARAMETER :: NatPC_keyw = (/"NATPC1","NATPC2"/)
  INTEGER, DIMENSION(2) :: NatPC = (/-1,-1/)
  LOGICAL, DIMENSION(2) :: NatPCSpecified = (/.false.,.false./)
  LOGICAL, DIMENSION(2) :: NEmbedSpecified = (/.false.,.false./)


  ! Manual selection of number of atoms in electrodes for single element systems
  CHARACTER(LEN=10), DIMENSION(2), PARAMETER :: NAtomEl_keyw = (/"NATOMEL1","NATOMEL2"/)
  INTEGER, DIMENSION(2) :: NAtomEL = (/0,0/)

  ! Switch on Fock matrix mixing (instead of density matrix) for damping
  LOGICAL :: FMixing = .FALSE. ; CHARACTER(len=10), PARAMETER :: FMixing_keyw = "FMIXING"
   
  ! Whether to compute the density matrix by integration along imaginary axis instead of 
  ! complex contour (default)
  LOGICAL :: DMImag = .false.; CHARACTER(len=10), PARAMETER :: DMImag_keyw = "DMIMAG"

  ! *****************
  ! Correlated Blocks
  ! *****************
  CHARACTER(LEN=10), PARAMETER :: CorrBl_keyw = "CORRBLOCKS"
  INTEGER :: NCorrBl = 0
  INTEGER, dimension(MaxAtm) :: CorrBeg=0, CorrEnd=0
  REAL*8, dimension(MaxAtm) :: UCoul=0, JHund=0

 ! Molecular Gap opening
  INTEGER :: NCorrBlM = 0 ; CHARACTER(LEN=9), PARAMETER :: CorrBlM_keyw = "MOLBLOCKS"
  INTEGER, dimension(MaxAtm) :: CorrBegM=0, CorrEndM=0
  REAL*8:: UPlus =  0.00d0 ; CHARACTER(len=5), PARAMETER :: Uplus_keyw = "UPLUS"

  ! Whether to perform DFT+U calculation
  LOGICAL :: DFTU = .false.; CHARACTER(len=10), PARAMETER :: DFTU_keyw = "DFT+U"
  
  ! Whether to fix density in correlated subspace (for charge self-consistency)
  Logical :: FixCorrDens = .false.; CHARACTER(len=10), PARAMETER :: FixCorrDens_keyw = "FIXCORRDE"

  ! Whether to calculate hybridization function
  Logical :: HybFunc = .false.; CHARACTER(len=10), PARAMETER :: HybFunc_keyw = "HYBFUNC"
  
  ! Non-orthogonal Bethe lattice: Deorthogonalize Bethe Lattice Self-energy
  LOGICAL :: Portho = .FALSE. ; CHARACTER(len=10), PARAMETER :: Portho_keyw = "PORTHO"

  ! Whether to diagonalize the correlated blocks
  LOGICAL :: DiagCorrBl = .FALSE. ; CHARACTER(len=10), PARAMETER :: DiagCorrBl_keyw = "DIAGCORRBL"

  ! *************************
  ! Spin transport parameters
  ! *************************

  ! Magnetic boundary conditions: U=up, D=down
  LOGICAL :: UD    = .FALSE. ; CHARACTER(len=10), PARAMETER :: UD_keyw = "UD"   
  LOGICAL :: DU    = .FALSE. ; CHARACTER(len=10), PARAMETER :: DU_keyw = "DU"   
  LOGICAL :: DD    = .FALSE. ; CHARACTER(len=10), PARAMETER :: DD_keyw = "DD"   

  ! Magnetization reversal of initial guess for all atoms starting from specified value
  INTEGER :: MRStart = 0 
  CHARACTER(len=10), PARAMETER :: MRStart_keyw = "MRSTART"
  
  ! Erase spin density for all atoms 
  LOGICAL :: SpinDel = .false. 
  CHARACTER(len=10), PARAMETER :: SpinDel_keyw = "SPINDEL"

  ! Atom spin manipulation of initial guess
  INTEGER :: NSpinEdit = 0
  INTEGER, DIMENSION( MaxAtm ) :: SpinEdit = 1
  CHARACTER(LEN=10), PARAMETER :: SpinEdit_keyw = "SPINEDIT"

  ! Number of steps with spinlock
  INTEGER :: NSpinLock = -1
  CHARACTER(len=10), PARAMETER :: NSpinLock_keyw = "NSPINLOCK"

  ! Convergence before switching off spin lock when NSPINLOCK < 0. Not an
  ! input keyword: read_parameters sets it to SL/10 once the input is read.
  REAL*8 :: SwOffSpL = 1.0d-3

  ! SOC
  LOGICAL :: soc = .FALSE. 
  CHARACTER(len=10), PARAMETER :: SOC_keyw = "SOC"  
  ! First keyword read that only has an effect with SOC (checked in validate_soc)
  CHARACTER(LEN=KEYW_LEN) :: SOCKeyUsed = ''
  
  ! Whether to include the spin-diagonal blocks of the SOC matrix in the SCF cycles           
  LOGICAL :: SCFSOC = .false.; CHARACTER(len=10), PARAMETER :: SCFSOC_keyw = "SCFSOC"    
  
  ! Global SOC multiplicative factor due to lack of nodal structure in basis set
  ! A value of 1.0 gives the exact SOC value as obtained from the integral
  REAL*8 :: soc_fac_p = 1.0d0
  CHARACTER(LEN=KEYW_LEN), PARAMETER :: SOC_FAC_P_keyw = "SOC_FAC_P"
  ! Global SOC multiplicative factor for D shells due to lack of nodal structure in basis set
  REAL*8 :: soc_fac_d = 1.0d0
  CHARACTER(LEN=KEYW_LEN), PARAMETER :: SOC_FAC_D_keyw = "SOC_FAC_D"
  ! Global SOC multiplicative factor for F shells due to lack of nodal structure in basis set
  REAL*8 :: soc_fac_f = 1.0d0
  CHARACTER(LEN=KEYW_LEN), PARAMETER :: SOC_FAC_F_keyw = "SOC_FAC_F"
  ! Global cutoff for Yukawa nuclear screening potential in the intra-atomic SOC implementation
  REAL*8 :: rcut = 2.0d0
  CHARACTER(LEN=KEYW_LEN), PARAMETER :: RCUT_keyw = "RCUT"

  ! Atom-by-atom SOC multiplicative factor due to lack of nodal structure in basis set and cutoff radius
  INTEGER :: NSocFacAtom = 0
  REAL*8, DIMENSION( MaxAtm) :: SOCFacAtomP, SOCFacAtomD, SOCFacAtomF, RCutAtom
  CHARACTER(LEN=10), PARAMETER :: SOCFacAtom_keyw = "SOCFACATOM"   

  ! Global SOC value for P shells (eV). Superseeds soc_fac if > 0.0
  REAL*8 :: soc_val_p = 0.0d0
  character(len=keyw_len), PARAMETER :: SOC_VAL_P_keyw = "SOC_VAL_P"
  ! Global SOC value for D shells (eV)
  REAL*8 :: soc_val_d = 0.0d0
  character(len=keyw_len), PARAMETER :: SOC_VAL_D_keyw = "SOC_VAL_D"
  ! Global SOC value for F shells (eV)
  REAL*8 :: soc_val_f = 0.0d0
  character(len=keyw_len), PARAMETER :: SOC_VAL_F_keyw = "SOC_VAL_F"

  !Atom-by-atom SOC value (eV). Superseeds SOC_FAC if > 0.0
  INTEGER :: NSOCValAtom = 0
  REAL*8, DIMENSION(MaxAtm) :: SOCValAtomP, SOCValAtomD,  SOCValAtomF
  CHARACTER(LEN=KEYW_LEN), PARAMETER :: SOCValAtom_keyw = "SOCVALATOM"

  ! Per-atom spin rotation, switched on by SPINROTATOM
  LOGICAL :: rot = .FALSE. 
  
  ! POL
  LOGICAL :: pol = .FALSE. 
  CHARACTER(len=10), PARAMETER :: POL_keyw = "POL"     
  
  ! Print all components of transmission
  LOGICAL :: tcomp = .FALSE. 
  CHARACTER(len=10), PARAMETER :: TCOMP_keyw = "TCOMP"    

  ! FULLPOL: full spin-polarization vector (Px, Py, Pz) of the transmission
  LOGICAL :: fullpol = .FALSE. 
  CHARACTER(len=10), PARAMETER :: FULLPOL_keyw = "FULLPOL"    
  
  ! Atom spin orientation manipulation of initial guess
  INTEGER :: NSpinRotAtom = 0
  REAL*8, DIMENSION( MaxAtm) :: SpinRotAtomTheta = 0.0d0, SpinRotAtomPhi = 0.0d0
  CHARACTER(LEN=10), PARAMETER :: SpinRotAtom_keyw = "SPINROTATOM"       

! Weak-field spin-only Zeeman effect. E_ZM=g*muB*B_i*m_i = 2*muB*B_i*S_i/hbar and S_i=0.5*hbar*sigma_i. So, E_ZM = muB*B_i*sigma_i with i=x,y,z
! See Zettili, Quantum Mechanics, 2nd ed., section 9.2.3.4. pp 484-485! 
! Positive for anti-parallel and negative for parallel spins. (Convention: muS=-1/2*g*muB*sigma=-muB*sigma)  
  LOGICAL :: ZM = .FALSE. 
  CHARACTER(len=10), PARAMETER :: ZM_keyw = "ZM"  
  
  ! Global Bx
  REAL*8 :: Bx = 0.0d0                           
  CHARACTER(len=10), PARAMETER :: Bx_keyw = "BX"
  
  ! Global By                                             
  REAL*8 :: By = 0.0d0                             
  CHARACTER(len=10), PARAMETER :: By_keyw = "BY"    

  ! Global Bz                                             
  REAL*8 :: Bz = 0.0d0                             
  CHARACTER(len=10), PARAMETER :: Bz_keyw = "BZ"      
  
  INTEGER :: NZMAtom = 0 
  REAL*8, DIMENSION( MaxAtm ) :: ZMAtomBx = 0.0d0, ZMAtomBy = 0.0d0,  ZMAtomBz = 0.0d0
  CHARACTER(LEN=10), PARAMETER :: ZMAtom_keyw = "ZMATOM"  
  
  ! *********************
  ! Output parameters
  ! *********************

  ! Print out Hamiltonian
  LOGICAL :: Hamilton = .FALSE. 
  CHARACTER(len=10), PARAMETER :: Hamilton_keyw = "HAMILTON"
  
  ! Print out Mulliken population analysis
  LOGICAL :: Mulliken = .FALSE. 
  CHARACTER(len=10), PARAMETER :: Mulliken_keyw = "MULLIKEN"
  
  
  ! Energy at which to evaluate the Projected DOS
  REAL*8:: DOSEnergy= 0.0d0       
  CHARACTER(len=10), PARAMETER :: DOSEnergy_keyw = "DOSENERGY"   

  ! Energy step 
  REAL*8:: EStep = 0.01d0       
  CHARACTER(len=10), PARAMETER :: EStep_keyw = "ESTEP"   
  
  ! Energy window from EW1 to EW2
  REAL*8:: EW1 = -3.00d0     
  CHARACTER(len=10), PARAMETER :: EW1_keyw = "EW1"  
  REAL*8:: EW2 =  3.00d0     
  CHARACTER(len=10), PARAMETER :: EW2_keyw = "EW2"  

  ! calculate LDOS for atom numbers from LDOS_BEG up to LDOS_END
  LOGICAL :: LDOSOutput = .false.
  CHARACTER(len=10), PARAMETER :: LDOS_keyw = "LDOS"
  LOGICAL :: LDOSBegSpecified = .false., LDOSEndSpecified = .false.

  INTEGER :: LDOS_Beg = 1      
  CHARACTER(len=10), PARAMETER :: LDOS_Beg_keyw = "LDOS_BEG" 
  INTEGER :: LDOS_End = 0      
  CHARACTER(len=10), PARAMETER :: LDOS_End_keyw = "LDOS_END" 
  
  
  ! Number of eigen channels to print out ( 0 = No diagonalization of T )
  INTEGER :: NChannels = 0     
  CHARACTER(len=10), PARAMETER :: NChannels_keyw = "NCHANNELS"
  
  ! Print out Bulk DOS
  LOGICAL :: LeadDOS = .FALSE. 
  CHARACTER(len=10), PARAMETER :: LeadDOS_keyw = "LEADDOS"  

  ! Write the band structure of 1D leads to Lead1Bands.dat, Lead2Bands.dat
  LOGICAL :: LeadBands = .FALSE.
  CHARACTER(len=10), PARAMETER :: LeadBands_keyw = "LEADBANDS"

  ! Write the density matrix to P.<job>.bin (binary, full precision) instead of P.<job>.dat (text)
  LOGICAL :: PBinary = .FALSE.
  CHARACTER(len=10), PARAMETER :: PBinary_keyw = "PBINARY"

  ! Eigen channel analysis with reduced transmission matrix
  INTEGER :: RedTransmB = 1      
  CHARACTER(len=10), PARAMETER :: RedTransmB_keyw = "RTM_BEG" 
  INTEGER :: RedTransmE = 0  
  CHARACTER(len=10), PARAMETER :: RedTransmE_keyw = "RTM_END" 
  
  ! Number of atom whose Hamiltonian to print out
  INTEGER :: PrtHatom = 0     
  CHARACTER(len=10), PARAMETER :: PrtHatom_keyw = "PRTATOM"

  PRIVATE :: read_line

CONTAINS
  ! **********************
  ! Read single input line
  ! **********************
  SUBROUTINE read_line( logfile, inpfile, ios )
    use util, only: upcase
    IMPLICIT NONE
    
    INTEGER, INTENT(in)  :: logfile, inpfile
    INTEGER, INTENT(out) :: ios
    
    CHARACTER          :: eqsign, comment
    CHARACTER(len=10)  :: keyword
    CHARACTER(LEN=100) :: strval
    REAL*8             :: rval,rvall,rvalll, rvallll
    INTEGER            :: ival, index, i, imax
    
    ! Jump comment lines
    READ (unit=inpfile,fmt=*,iostat=ios), comment
    IF( ios /= 0 .OR. trim(comment) == '!' ) RETURN
    BACKSPACE inpfile

    READ (unit=inpfile,fmt=*,iostat=ios), keyword
    IF( ios /= 0 ) RETURN

    call upcase(keyword)

    ! Evaluating keys 
    SELECT CASE ( keyword )
    CASE ( alpha_keyw     ,&
         & ChargeAcc_keyw ,&
         & PAcc_keyw ,&
         & FermiAcc_keyw  ,&
         & SelfAcc_keyw   ,&
         & L1DAlpha_keyw ,&
         & Small_keyw   ,&
         & SmallD_keyw   ,&
         & Bias_keyw      ,&
         & QExcess_keyw   ,&
         & eta_keyw       ,&
         & gamma_keyw       ,&
         & glue_keyw      ,&
         & SL_keyw        ,&
         & FermiStart_keyw,&
         & EFMax_keyw     ,&
         & EStep_keyw     ,&
         & DOSEnergy_keyw     ,&
         & Overlap_keyw   ,&
         & SOC_FAC_P_keyw  ,&  
         & SOC_FAC_D_keyw  ,&  
         & SOC_FAC_F_keyw  ,&
         & RCUT_keyw  ,&  
         & SOC_VAL_P_keyw   ,&
         & SOC_VAL_D_keyw   ,&
         & SOC_VAL_F_keyw   ,&         
         & Bx_keyw   ,&
         & By_keyw   ,&
         & Bz_keyw   ,&         
         & EW1_keyw       ,&
         & EW2_keyw   ,&
         & UPlus_keyw       ,&
         & Infty_keyw   )
       !
       ! 1. looking for real variables
       !
       BACKSPACE inpfile
       READ (unit=inpfile,fmt=*,iostat=ios), keyword, eqsign, rval      
       IF( ios /= 0 .OR. eqsign /= '=' ) RETURN 

       call upcase(keyword)
       
       SELECT CASE ( keyword )
       CASE ( alpha_keyw )
          alpha = rval
       CASE ( ChargeAcc_keyw )
          ChargeA = rval
       CASE ( FermiAcc_keyw )
          FermiA = rval
       CASE ( PAcc_keyw )
          PA = rval
       CASE ( SelfAcc_keyw )
          SelfAcc = rval
       CASE ( L1DAlpha_keyw )
          L1DAlpha = rval
       CASE ( Small_keyw )
          Small = rval
       CASE ( SmallD_keyw )
          SmallD = rval
       CASE ( Bias_keyw )
          BiasVoltage = rval
       CASE ( QExcess_keyw )
          QExcess = rval 
       CASE ( eta_keyw )
          eta = rval
       CASE ( gamma_keyw )
          gamma = rval
       CASE ( glue_keyw )
          glue = rval
       CASE ( SL_keyw )
          SL = rval
       CASE ( FermiStart_keyw ) 
          FermiStart = rval
       CASE ( EFMax_keyw )
          EFMax = rval
       CASE ( DOSEnergy_keyw ) 
          DOSEnergy = rval
       CASE ( EStep_keyw ) 
          EStep = rval
       CASE ( Overlap_keyw ) 
          Overlap = rval
       CASE( SOC_FAC_P_keyw )
          soc_fac_p = rval    
          CALL note_soc_key( SOC_FAC_P_keyw )
       CASE( SOC_FAC_D_keyw )
          soc_fac_d = rval    
          CALL note_soc_key( SOC_FAC_D_keyw )
       CASE( SOC_FAC_F_keyw )
          soc_fac_f = rval
          CALL note_soc_key( SOC_FAC_F_keyw )
       CASE( RCUT_keyw )
          rcut = rval                                               
          CALL note_soc_key( RCUT_keyw )
       CASE ( SOC_VAL_P_keyw ) 
          soc_val_p = rval
          CALL note_soc_key( SOC_VAL_P_keyw )
       CASE ( SOC_VAL_D_keyw ) 
          soc_val_d = rval   
          CALL note_soc_key( SOC_VAL_D_keyw )
       CASE ( SOC_VAL_F_keyw ) 
          soc_val_f = rval                     
          CALL note_soc_key( SOC_VAL_F_keyw )
       CASE ( BX_keyw ) 
          Bx = rval
       CASE ( BY_keyw ) 
          By = rval
       CASE ( BZ_keyw ) 
          Bz = rval
       CASE ( EW1_keyw ) 
          EW1 = rval
       CASE ( EW2_keyw ) 
          EW2 = rval
       CASE ( INFTY_keyw ) 
          Infty = rval          
       CASE ( UPlus_keyw ) 
          Uplus = rval          
       END SELECT
       
    CASE ( LDOS_Beg_keyw, LDOS_End_keyw, NChannels_keyw, RedTransmB_keyw, RedTransmE_keyw, &
         MRStart_keyw, NSpinLock_keyw, NEmbed_keyw(1), NEmbed_keyw(2), NatPC_keyw(1), NatPC_keyw(2), NPC_keyw, NPCSkip_keyw, NAtomEl_keyw(1), NAtomEl_keyw(2), &
         NPulay_keyw, Max_keyw, Nip_keyw, PrtHatom_keyw )
       !
       ! 2. looking for integer variables
       !
       BACKSPACE inpfile
       READ (unit=inpfile,fmt=*,iostat=ios), keyword, eqsign, ival      
       IF( ios /= 0 .OR. eqsign /= '=' ) RETURN 
       
       call upcase(keyword)

       SELECT CASE ( keyword )
       CASE ( LDOS_Beg_keyw )
          LDOS_Beg = ival
          LDOSBegSpecified = .true.
       CASE ( LDOS_End_keyw )
          LDOS_End = ival
          LDOSEndSpecified = .true.
       CASE( NChannels_keyw )
          NChannels = ival
       CASE( RedTransmB_keyw )
          RedTransmB = ival
       CASE( RedTransmE_keyw )
          RedTransmE = ival
       CASE( MRStart_keyw )
           MRStart = ival
       CASE( NSpinLock_keyw )
          NSpinLock = ival
       CASE( NEmbed_keyw(1) )
          NEmbed(1) = ival
          NEmbedSpecified(1) = .true.
       CASE( NEmbed_keyw(2) )
          NEmbed(2) = ival
          NEmbedSpecified(2) = .true.
       CASE( NatPC_keyw(1) )
          NatPC(1) = ival
          NatPCSpecified(1) = .true.
       CASE( NatPC_keyw(2) )
          NatPC(2) = ival
          NatPCSpecified(2) = .true.
       CASE( NPC_keyw )
          NPC = ival
       CASE( NPCSkip_keyw )
          NPCSkip = ival
       CASE( NAtomEl_keyw(1) )
          NAtomEl(1) = ival
       CASE( NAtomEl_keyw(2) )
          NAtomEl(2) = ival
       CASE( NPulay_keyw )
          NPulay = ival
       CASE( Max_keyw )
          Max = ival
       CASE( Nip_keyw )
          NIP = ival
       CASE( PrtHatom_keyw )
          PrtHatom = ival 

       END SELECT
       
    CASE ( ElType_keyw(1), ElType_keyw(2), BLPar_keyw(1), BLPar_keyw(2) )
       !
       ! 3. looking for string variables
       !
       BACKSPACE inpfile
       READ (unit=inpfile,fmt=*,iostat=ios), keyword, eqsign, strval
       IF( ios /= 0 .OR. eqsign /= '=' ) RETURN 

       call upcase(keyword)

       SELECT CASE ( keyword )
       CASE( ElType_keyw(1) ) 
          ElType(1) = strval
       CASE( ElType_keyw(2) )
          ElType(2) = strval
       CASE( BLPar_keyw(1) ) 
          BLPar(1) = strval
       CASE( BLPar_keyw(2) )
          BLPar(2) = strval
       END SELECT
       !
       ! 4. Logical switches
       !
    CASE ( DU_keyw )
       DU = .TRUE.
    CASE ( UD_keyw )
       UD = .TRUE.
    CASE ( DD_keyw )
       DD = .TRUE.
    CASE ( LDOS_keyw )
       LDOSOutput = .TRUE.
    CASE ( LeadDOS_keyw )
       LeadDOS = .TRUE.
    CASE ( PBinary_keyw )
       PBinary = .TRUE.
    CASE ( Hamilton_keyw )
       Hamilton = .TRUE.
    CASE ( Mulliken_keyw )
       Mulliken = .TRUE.
    CASE ( LeadBands_keyw )
       LeadBands = .TRUE.
    CASE ( DropSkip_keyw )
       DropSkip = .TRUE.
    CASE ( Align1D_keyw )
       Align1D = .TRUE.
    CASE ( AdaptiveQuad_keyw )
       AdaptiveQuad = .true.
    CASE ( QScan_keyw )
       QScan = .true.
    CASE ( BLBrent_keyw )
       BLBrent = .true.
    CASE ( BLSecant_keyw )
       BLBrent = .false.
    CASE ( DevMuller_keyw )
       DevMuller = .true.
    CASE ( DevBrent_keyw )
       DevMuller = .false.
    CASE ( FullAcc_keyw )
       FullAcc = .TRUE.
    CASE ( DFTU_keyw )
       DFTU = .true.
    CASE ( HybFunc_keyw )
       HybFunc = .true.
    CASE ( FixCorrDens_keyw )
       FixCorrDens = .true.
    CASE ( Portho_keyw )
       Portho = .true.
    CASE ( DiagCorrBl_keyw )
       DiagCorrBl = .true.
    CASE ( SOC_keyw )
       soc = .true.   
    CASE ( SCFSOC_keyw )  
       SCFSOC = .true.           
       CALL note_soc_key( SCFSOC_keyw )
    CASE ( POL_keyw )
       pol = .true.  
    CASE ( TCOMP_keyw )   
       tcomp = .true.                             
    CASE ( FULLPOL_keyw )   
       fullpol = .true.                             
    CASE ( ZM_keyw )   
       ZM = .true.                          
    CASE ( SpinDel_keyw )
       SpinDel = .true.
    CASE ( FMixing_keyw )
       FMixing = .true.
    CASE ( DMImag_keyw )
       DMImag = .true.
    CASE ( FixEFermi_keyw )
       FixEFErmi = .true.
       !
       ! 5. Integer arrays
       !
    CASE ( SPINEDIT_keyw )
       READ (unit=inpfile,fmt=*,iostat=ios), NSpinEdit
       IF( ios /= 0 ) RETURN 
       DO i=1,NSpinEdit
          READ (unit=inpfile,fmt=*,iostat=ios), index, ival
          IF( ios /= 0 ) RETURN 
          IF( abs(ival) > 1 )THEN
             WRITE( unit=logfile, fmt=* ) "ERROR - Illegal spin value in SPINEDIT field"
             WRITE( unit=logfile, fmt=* ) "Allowed values: -1, 0, 1"
             ios = 1
             RETURN
          END IF
          IF( index > MaxAtm .OR. index < 1 )THEN
             WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in SPINEDIT field"
             WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... 10000"
             ios = 1
             RETURN
          END IF
          SpinEdit( index ) = ival
       END DO
       
    CASE ( CorrBl_keyw )
       READ (unit=inpfile,fmt=*,iostat=ios), NCorrBl
       print *, "Correlated Blocks: NCorrBlocks = ", NCorrBl
       IF( ios /= 0 ) RETURN 
       DO i=1,NCorrBl
          READ (unit=inpfile,fmt=*,iostat=ios), CorrBeg(i), CorrEnd(i), UCoul(i), JHund(i)
          print *, CorrBeg(i), CorrEnd(i)
          print *, UCoul(i), JHund(i)
          IF( ios /= 0 ) RETURN 
          IF( CorrBeg(i) < 1 .OR. CorrEnd(i) < 1 )THEN
             WRITE( unit=logfile, fmt=* ) "ERROR - Negative number for begin or end of correlated block in CORRBLOCK Field"
             ios = 1
             RETURN
          END IF
       END DO

    CASE ( CorrBlM_keyw )
       READ (unit=inpfile,fmt=*,iostat=ios), NCorrBlM
       print *, "Correlated Molecular Blocks = ", NCorrBlM
       IF( ios /= 0 ) RETURN 
       DO i=1,NCorrBlM
          READ (unit=inpfile,fmt=*,iostat=ios), CorrBegM(i), CorrEndM(i)
          print *, CorrBegM(i), CorrEndM(i)
          IF( ios /= 0 ) RETURN 
          IF( CorrBegM(i) < 1 .OR. CorrEndM(i) < 1 )THEN
             WRITE( unit=logfile, fmt=* ) "ERROR - Negative number for begin or end of molecular block"
             ios = 1
             RETURN
          END IF
       END DO

    CASE ( PFix_keyw )
       PFix = .TRUE.
       READ (unit=inpfile,fmt=*,iostat=ios), densitymatrixx
       if (ios /= 0) RETURN

    CASE ( NFix_keyw )
       BACKSPACE inpfile
       READ (unit=inpfile,fmt=*,iostat=ios), keyword, eqsign, NFix      
       call upcase(keyword)
       IF( ios /= 0 .OR. eqsign /= '=' ) RETURN 
       READ (unit=inpfile,fmt=*,iostat=ios), (IFix(i),i=1,NFix)
       if (ios /= 0) RETURN
       DO i=1,NFix
          IF( IFix(i) > MaxAtm .OR. IFix(i) < 1 )THEN
             WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in NFix field"
             WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... MaxAtm"
             ios = 1
             RETURN
          END IF
       END DO      
       !                  
       ! 5. Real arrays
       !
    CASE ( SOCFACATOM_keyw )
      CALL note_soc_key( SOCFacAtom_keyw )
      SOCFacAtomP=soc_fac_p
      SOCFacAtomD=soc_fac_d
      SOCFacAtomF=soc_fac_f
      RcutAtom = rcut
      READ (unit=inpfile,fmt=*,iostat=ios) NSOCFacAtom
      IF( ios /= 0 ) RETURN 
      DO i=1,NSOCFacAtom
         READ (unit=inpfile,fmt=*,iostat=ios) index, rval, rvall, rvalll, rvallll
         IF( ios /= 0 ) RETURN 
         IF( rval < 0.0d0 .OR. rvall < 0.0d0 .OR. rvalll < 0.0d0 .OR. rvallll < 0.0d0)THEN
            WRITE( unit=logfile, fmt=* ) "ERROR - Negative value not allowed in SOCFACATOM Field"
            ios = 1
            RETURN
         END IF 
         IF( index > MaxAtm .OR. index < 1 )THEN
            WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in SOCFACATOM field"
            WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... 10000"
            ios = 1
            RETURN
         END IF
         SOCFacAtomP( index ) = rval
         SOCFacAtomD( index ) = rvall
         SOCFacAtomF( index ) = rvalll
         RCutAtom( index ) = rvallll
      END DO       
                         
    CASE ( SOCValAtom_keyw )
      CALL note_soc_key( SOCValAtom_keyw )
      SOCValAtomP=soc_val_p
      SOCValAtomD=soc_val_d
      SOCValAtomF=soc_val_f
      READ (unit=inpfile,fmt=*,iostat=ios) NSOCValAtom
      IF( ios /= 0 ) RETURN
      DO i=1,NSOCValAtom
         READ (unit=inpfile,fmt=*,iostat=ios) index, rval, rvall, rvalll
         IF( ios /= 0 ) RETURN
         IF( rval < 0.0d0 .OR. rvall < 0.0d0 .OR. rvalll < 0.0d0)THEN
            WRITE( unit=logfile, fmt=* ) "ERROR - Negative value not allowed in SOCVALATOM Field"
            ios = 1
            RETURN
         END IF
         IF( index > 10000 .OR. index < 1 )THEN
            WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in SOCVALATOM field"
            WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... 10000"
            ios = 1
            RETURN
         END IF
         SOCValAtomP( index ) = rval
         SOCValAtomD( index ) = rvall
         SOCValAtomF( index ) = rvalll
      END DO

    CASE ( SPINROTATOM_keyw )
           READ (unit=inpfile,fmt=*,iostat=ios) NSpinRotAtom
           IF( ios /= 0 ) RETURN 
           rot = NSpinRotAtom > 0
           DO i=1,NSpinRotAtom
              READ (unit=inpfile,fmt=*,iostat=ios) index, rval, rvall
              IF( ios /= 0 ) RETURN 
              IF( abs(rval) > 180.0d0 )THEN
                 WRITE( unit=logfile, fmt=* ) "ERROR - Illegal theta value in SPINROTATOM field"
                 WRITE( unit=logfile, fmt=* ) "Allowed values: -180\BA ... 180\BA"
                 ios = 1
                 RETURN
              END IF
              IF( abs(rvall) > 360.0d0 )THEN                                               
                 WRITE( unit=logfile, fmt=* ) "ERROR - Illegal phi value in SPINROTATOM field"
                 WRITE( unit=logfile, fmt=* ) "Allowed values: -360\BA ... 360\BA"                 
                 ios = 1                                                                  
                 RETURN                                                                   
              END IF                                                                      
              IF( index > MaxAtm .OR. index < 1 )THEN
                 WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in SPINROTATOM field"
                 WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... 10000"
                 ios = 1
                 RETURN
              END IF
              SpinRotAtomTheta( index ) = rval
              SpinRotAtomPhi( index ) = rvall
           END DO


    CASE ( ZMATOM_keyw )
      READ (unit=inpfile,fmt=*,iostat=ios), NZMAtom
      IF( ios /= 0 ) RETURN 
      DO i=1,NZMAtom
         READ (unit=inpfile,fmt=*,iostat=ios), index, rval, rvall, rvalll
         IF( ios /= 0 ) RETURN 
         IF( index > MaxAtm .OR. index < 1 )THEN
            WRITE( unit=logfile, fmt=* ) "ERROR - Illegal atom number in ZMAtom field"
            WRITE( unit=logfile, fmt=* ) "Allowed values: 1 ... 10000"
            ios = 1
            RETURN
         END IF
         ZMAtomBx( index ) = rval
         ZMAtomBy( index ) = rvall
         ZMAtomBz( index ) = rvalll
      END DO
      

    CASE default
       WRITE( unit=logfile, fmt=* ) "ERROR - Undefined keyword: ", keyword
       ios = 1 ! Abort reading 
    END SELECT    

    RETURN
  END SUBROUTINE read_line
  
  ! ***************
  ! Read input file
  ! ***************
  ! Rem: Does not give the correct line number because 
  !      empty lines are simply overread in subroutine readline
  !      What could we do?
  !
  SUBROUTINE read_parameters( logfile, inpfile, ios, xxx )
    IMPLICIT NONE
    
    INTEGER, INTENT(in)  :: logfile, inpfile
    INTEGER, INTENT(out) :: ios
    INTEGER :: nline = 0
    CHARACTER(LEN=50) :: xxx
    
    WRITE( unit=logfile, fmt=* ) 'Scanning ',trim(xxx)//'.ant',' file for parameter specifications...'
    
    DO 
       CALL read_line( logfile, inpfile, ios )
       nline = nline+1
       !print *,nline
       !IF( ios == 1 ) WRITE ( unit=logfile, fmt=* ) "  in line No. " , nline
       IF( ios /= 0 ) EXIT
    END DO
    
    IF( ios > 0  ) THEN
       WRITE ( unit=logfile, fmt=* ) "Error reading ANT input file"
       STOP 1
    END IF
    ! Spin locking (NSPINLOCK < 0) is switched off once RMSDP < SL/10
    SwOffSpL = SL/10.0d0
    CALL resolve_lead_cells(logfile)
    CALL validate_ldos(logfile)
    CALL validate_soc(logfile)
    IF( ios < 0 ) WRITE ( unit=logfile, fmt=* ) "Done."    
  END SUBROUTINE read_parameters
  

  SUBROUTINE note_soc_key(keyw)
    CHARACTER(*), INTENT(in) :: keyw
    IF (len_trim(SOCKeyUsed) == 0) SOCKeyUsed = keyw
  END SUBROUTINE note_soc_key

  ! SCFSOC and the SOC modifiers are ignored unless SOC builds the SOC matrix.
  SUBROUTINE validate_soc(logfile)
    INTEGER, INTENT(in) :: logfile
    IF (.not.soc .and. len_trim(SOCKeyUsed) > 0) THEN
       WRITE(logfile,*) 'ERROR: ',trim(SOCKeyUsed),' requires SOC; add the SOC keyword to the .ant file'
       STOP 1
    END IF
  END SUBROUTINE validate_soc

  SUBROUTINE validate_ldos(logfile)
    INTEGER, INTENT(in) :: logfile
    IF (LDOSOutput) THEN
       IF (.not.LDOSBegSpecified .or. .not.LDOSEndSpecified) THEN
          WRITE(logfile,*) 'ERROR: LDOS requires both LDOS_BEG and LDOS_END'
          STOP 1
       END IF
       IF (LDOS_Beg<1 .or. LDOS_End<LDOS_Beg .or. LDOS_End>GetNAtoms()) THEN
          WRITE(logfile,*) 'ERROR: LDOS requires 1 <= LDOS_BEG <= LDOS_END <= number of atoms'
          STOP 1
       END IF
    ELSE IF (LDOSBegSpecified .or. LDOSEndSpecified) THEN
       WRITE(logfile,*) 'WARNING: LDOS_BEG/LDOS_END supplied without LDOS; local DOS is disabled'
    END IF
  END SUBROUTINE validate_ldos

  SUBROUTINE resolve_lead_cells(logfile)
    INTEGER, INTENT(in) :: logfile
    INTEGER :: lead
    DO lead=1,2
       IF (ElType(lead) == '1DLEAD') THEN
          IF (NatPCSpecified(lead) .and. NatPC(lead) <= 0) THEN
             WRITE(logfile,*) 'ERROR: specify positive ',trim(NatPC_keyw(lead)), ' for 1DLEAD'
             STOP 1
          END IF
          IF (NEmbedSpecified(lead)) THEN
             IF (NatPCSpecified(lead) .and. NatPC(lead) /= NEmbed(lead)) THEN
                WRITE(logfile,*) 'ERROR: conflicting ',trim(NatPC_keyw(lead)), &
                     ' and ',trim(NEmbed_keyw(lead))
                STOP 1
             END IF
             IF (.not. NatPCSpecified(lead)) NatPC(lead) = NEmbed(lead)
             WRITE(logfile,*) 'WARNING: ',trim(NEmbed_keyw(lead)), &
                  ' is deprecated for 1DLEAD; use ',trim(NatPC_keyw(lead))
          END IF
          IF (NatPC(lead) <= 0) THEN
             WRITE(logfile,*) 'ERROR: specify positive ',trim(NatPC_keyw(lead)), ' for 1DLEAD'
             STOP 1
          END IF
          IF (NPCSkip < 0) THEN
             WRITE(logfile,*) 'ERROR: ',trim(NPCSkip_keyw), ' must be 0 or positive'
             STOP 1
          END IF
          ! Cluster analysis still uses NEmbed as its internal boundary count.
          NEmbed(lead) = NatPC(lead)
       ELSE IF (NatPCSpecified(lead)) THEN
          WRITE(logfile,*) 'ERROR: ',trim(NatPC_keyw(lead)), ' requires TYPE = 1DLEAD'
          STOP 1
       END IF
    END DO
    ! NPCSKIP and DROPSKIP only act on periodic 1D leads
    IF (NPCSkip /= 0 .and. ElType(1) /= '1DLEAD' .and. ElType(2) /= '1DLEAD') THEN
       WRITE(logfile,'(3A)') ' WARNING: ',trim(NPCSkip_keyw), &
            ' only works with 1DLEAD electrodes (TYPE1 or TYPE2 = 1DLEAD); it is ignored'
    END IF
    IF (DropSkip .and. ElType(1) /= '1DLEAD' .and. ElType(2) /= '1DLEAD') THEN
       WRITE(logfile,'(3A)') ' WARNING: ',trim(DropSkip_keyw), &
            ' only works with 1DLEAD electrodes (TYPE1 or TYPE2 = 1DLEAD); it is ignored'
    END IF
    IF (Align1D .and. ElType(1) /= '1DLEAD' .and. ElType(2) /= '1DLEAD') THEN
       WRITE(logfile,'(3A)') ' WARNING: ',trim(Align1D_keyw), &
            ' only works with 1DLEAD electrodes (TYPE1 or TYPE2 = 1DLEAD); it is ignored'
    END IF
  END SUBROUTINE resolve_lead_cells

  ! **************************************
  ! write actual parameters to output file
  ! **************************************
  SUBROUTINE write_parameters( logfile )
    IMPLICIT NONE
    
    INTEGER, INTENT(in) :: logfile

    INTEGER :: i
    
    WRITE(unit=logfile,fmt=*) "****************************"
    WRITE(unit=logfile,fmt=*) "Basic calculation parameters"
    WRITE(unit=logfile,fmt=*) "****************************"
    WRITE(unit=logfile,fmt=*) alpha_keyw, " = ", alpha
    WRITE(unit=logfile,fmt=*) NPulay_keyw, " = ", NPulay
    WRITE(unit=logfile,fmt=*) ChargeAcc_keyw, " = ", ChargeA, " %"
    WRITE(unit=logfile,fmt=*) FermiAcc_keyw, " = ", FermiA, " %"
    WRITE(unit=logfile,fmt=*) PAcc_keyw, " = ", PA, " %"
    WRITE(unit=logfile,fmt=*) SL_keyw, " = ", SL    
    WRITE(unit=logfile,fmt=*) FullAcc_keyw, " = ", FullAcc
    WRITE(unit=logfile,fmt=*) Max_keyw, " = ", Max
    WRITE(unit=logfile,fmt=*) Nip_keyw, " = ", NIP
    WRITE(unit=logfile,fmt=*) '1D lead Fermi search: periodic band filling'
    WRITE(unit=logfile,fmt=*) AdaptiveQuad_keyw, " = ", AdaptiveQuad
    WRITE(unit=logfile,fmt=*) QScan_keyw, " = ", QScan
    WRITE(unit=logfile,fmt=*) BLBrent_keyw, " = ", BLBrent
    WRITE(unit=logfile,fmt=*) DevMuller_keyw, " = ", DevMuller
    WRITE(unit=logfile,fmt=*) SelfAcc_keyw, " = ", SelfAcc
    WRITE(unit=logfile,fmt=*) L1DAlpha_keyw, " = ", L1DAlpha
    WRITE(unit=logfile,fmt=*) Small_keyw, " = ", Small
    WRITE(unit=logfile,fmt=*) SmallD_keyw, " = ", SmallD, " A"
    WRITE(unit=logfile,fmt=*) Bias_keyw, " = ", BiasVoltage, " V"
    WRITE(unit=logfile,fmt=*) QExcess_keyw, " = ", QExcess, "electrons"
    WRITE(unit=logfile,fmt=*) eta_keyw, " = ", eta
    WRITE(unit=logfile,fmt=*) gamma_keyw, " = ", gamma
    WRITE(unit=logfile,fmt=*) glue_keyw, " = ", glue
    WRITE(unit=logfile,fmt=*) FermiStart_keyw, " = ", FermiStart, " eV"
    IF( EFMax < huge(1d0) ) WRITE(unit=logfile,fmt=*) EFMax_keyw, " = ", EFMax, " eV"
    WRITE(unit=logfile,fmt=*) FixEFermi_keyw, " = ", FixEFermi
    WRITE(unit=logfile,fmt=*) DMImag_keyw, " = ", DMImag
    WRITE(unit=logfile,fmt=*) FMixing_keyw, " = ", FMixing
    WRITE(unit=logfile,fmt=*) "************************"
    WRITE(unit=logfile,fmt=*) "Bethe lattice parameters"
    WRITE(unit=logfile,fmt=*) "************************"
    WRITE(unit=logfile,fmt=*) ElType_keyw(1), " = ", ElType(1)
    WRITE(unit=logfile,fmt=*) ElType_keyw(2), " = ", ElType(2)
    WRITE(unit=logfile,fmt=*) BLPar_keyw(1), " = ", BLPar(1)
    WRITE(unit=logfile,fmt=*) BLPar_keyw(2), " = ", BLPar(2)
    DO i=1,2
       IF (ElType(i) == '1DLEAD') THEN
          WRITE(logfile,*) NatPC_keyw(i), ' = ', NatPC(i)
       ELSE IF (NEmbed(i) == 0) THEN
          WRITE(logfile,*) NEmbed_keyw(i), ' = ? '
       ELSE
          WRITE(logfile,*) NEmbed_keyw(i), ' = ', NEmbed(i)
       END IF
    END DO
    WRITE(unit=logfile,fmt=*) NPC_keyw, " = ", NPC
    WRITE(unit=logfile,fmt=*) NPCSkip_keyw, " = ", NPCSkip
    WRITE(unit=logfile,fmt=*) DropSkip_keyw, " = ", DropSkip
    WRITE(unit=logfile,fmt=*) Align1D_keyw, " = ", Align1D
    if (NAtomEl(1) == 0) then
    WRITE(unit=logfile,fmt=*) NAtomEl_keyw(1), " = ? "
    else
    WRITE(unit=logfile,fmt=*) NAtomEl_keyw(1), " = ", NAtomEl(1)
    end if
    if (NAtomEl(2) == 0) then
    WRITE(unit=logfile,fmt=*) NAtomEl_keyw(2), " = ? "
    else
    WRITE(unit=logfile,fmt=*) NAtomEl_keyw(2), " = ", NAtomEl(2)
    end if
    if (Overlap < 0.0) then
    WRITE(unit=logfile,fmt=*) Overlap_keyw, " = System Overlap"
    else
    WRITE(unit=logfile,fmt=*) Overlap_keyw, " = ", Overlap
    end if
    if (PFix) then
       WRITE(unit=logfile,fmt=*) "****************************"
       WRITE(unit=logfile,fmt=*) "Supplementary density matrix"
       WRITE(unit=logfile,fmt=*) "****************************"
       WRITE(unit=logfile,fmt=*) "Supplementary Density Matrix  ", densitymatrixx
       WRITE(unit=logfile,fmt=*) NFix_keyw, " = ", (IFix(i), i=1,NFix)
    end if
    WRITE(unit=logfile,fmt=*) "**********************************"
    WRITE(unit=logfile,fmt=*) "Spin-resolved transport parameters"
    WRITE(unit=logfile,fmt=*) "**********************************"
    WRITE(unit=logfile,fmt=*) "SWOFFSPL   = ", SwOffSpL, " (SL/10)"
    WRITE(unit=logfile,fmt=*) NSpinLock_keyw, " = ", NSpinLock
    WRITE(unit=logfile,fmt=*) DU_keyw, " = ", DU
    WRITE(unit=logfile,fmt=*) UD_keyw, " = ", UD
    WRITE(unit=logfile,fmt=*) DD_keyw, " = ", DD
    WRITE(unit=logfile,fmt=*) MRStart_keyw, " = ", MRStart
    WRITE(unit=logfile,fmt=*) SpinDel_keyw, " = ", SpinDel
    WRITE(unit=logfile,fmt=*) SpinEdit_keyw, " = ", NSpinEdit
    DO i=1,MaxAtm
       IF( SpinEdit(i) .NE. 1 ) WRITE(unit=logfile,fmt=*) i, SpinEdit(i)
    END DO
    WRITE(unit=logfile,fmt=*) SOC_keyw, " = ", soc
    WRITE(unit=logfile,fmt=*) SCFSOC_keyw, " = ", SCFSOC         
    WRITE(unit=logfile,fmt=*) RCUT_keyw, " = ", rcut, " Bohr"
    WRITE(unit=logfile,fmt=*) SOC_FAC_P_keyw, " = ", soc_fac_p
    WRITE(unit=logfile,fmt=*) SOC_FAC_D_keyw, " = ", soc_fac_d
    WRITE(unit=logfile,fmt=*) SOC_FAC_F_keyw, " = ", soc_fac_f
    WRITE(unit=logfile,fmt=*) SOCFacAtom_keyw, " = ", NSOCFacAtom
    if (NSOCFacAtom > 0) then
       DO i=1,GetNAtoms()     
          WRITE(unit=logfile,fmt='(I4,F11.4,F11.4,F11.4,F11.4)') i, SOCFacAtomP(i), SOCFacAtomD(i), SOCFacAtomF(i), RCutAtom(i)
       END DO
    end if 
    WRITE(unit=logfile,fmt=*) SOC_VAL_P_keyw, " = ", soc_val_p, " eV"
    WRITE(unit=logfile,fmt=*) SOC_VAL_D_keyw, " = ", soc_val_d, " eV"
    WRITE(unit=logfile,fmt=*) SOC_VAL_F_keyw, " = ", soc_val_f, " eV"
    WRITE(unit=logfile,fmt=*) SOCValAtom_keyw, " = ", NSOCValAtom
    if (NSOCValAtom > 0) then
       DO i=1,GetNAtoms()     
          WRITE(unit=logfile,fmt='(I4,F11.4,F11.4,F11.4,F11.4)') i, SOCValAtomP(i), SOCValAtomD(i), SOCValAtomF(i)
       END DO
    end if 
    WRITE(unit=logfile,fmt=*) POL_keyw, " = ", pol     
    WRITE(unit=logfile,fmt=*) TCOMP_keyw, " = ", tcomp         
    WRITE(unit=logfile,fmt=*) FULLPOL_keyw, " = ", fullpol         
    WRITE(unit=logfile,fmt=*) ZM_keyw, " = ", ZM
    WRITE(unit=logfile,fmt=*) Bx_keyw, " = ", BX, " Tesla"
    WRITE(unit=logfile,fmt=*) By_keyw, " = ", BY, " Tesla"
    WRITE(unit=logfile,fmt=*) Bz_keyw, " = ", BZ, " Tesla"                         
    WRITE(unit=logfile,fmt=*) SpinRotAtom_keyw, " = ", NSpinRotAtom
    DO i=1,MaxAtm
       IF( SpinRotAtomTheta(i) /= 0.0d0 .OR. SpinRotAtomPhi(i) /= 0.0d0 ) WRITE(unit=logfile,fmt='(I4,F11.4,F11.4)') i, SpinRotAtomTheta(i), SpinRotAtomPhi(i)
    END DO                                                                  
    WRITE(unit=logfile,fmt=*) ZMAtom_keyw, " = ", NZMAtom
    DO i=1,MaxAtm
       IF( dabs(ZMAtomBx(i)) > 0.0d0 .OR. dabs(ZMAtomBy(i)) > 0.0d0 .OR. dabs(ZMAtomBz(i)) > 0.0d0 ) WRITE(unit=logfile,fmt='(I4,F11.4,F11.4,F11.4)') i, ZMAtomBx(i), ZMAtomBy(i), ZMAtomBz(i)
    END DO            
    WRITE(unit=logfile,fmt=*) "***********************"
    WRITE(unit=logfile,fmt=*) "Correlations parameters"
    WRITE(unit=logfile,fmt=*) "***********************"
    WRITE(unit=logfile,fmt=*) CorrBl_keyw, " = ", NCorrBl
    DO i=1,NCorrBl
       WRITE(unit=logfile,fmt='(A,I2,A,I4,A,I4,A,F5.3,A,F5.3)'), " CorrBl. #", i, ":  ", CorrBeg(i), " - ", CorrEnd(i), " U=", UCoul(i), " J=", JHund(i)
    END DO
    WRITE(unit=logfile,fmt=*) POrtho_keyw, " = ", POrtho
    WRITE(unit=logfile,fmt=*) HybFunc_keyw, " = ", HybFunc
    WRITE(unit=logfile,fmt=*) DFTU_keyw, " = ", DFTU
    WRITE(unit=logfile,fmt=*) DiagCorrBl_keyw, " = ", DiagCorrBl
    WRITE(unit=logfile,fmt=*) CorrBlM_keyw, " = ", NCorrBlM
    DO i=1,NCorrBlM
       WRITE(unit=logfile,fmt='(A,I2,A,I4,A,I4,A,F5.3,A,F5.3)'), " MolBl. #", i, ":  ", CorrBegM(i), " - ", CorrEndM(i)
    END DO
    WRITE(unit=logfile,fmt=*) UPlus_keyw, " = ", UPlus
    WRITE(unit=logfile,fmt=*) "*****************"
    WRITE(unit=logfile,fmt=*) "Output parameters"
    WRITE(unit=logfile,fmt=*) "*****************"
    WRITE(unit=logfile,fmt=*) Hamilton_keyw, " = ", Hamilton
    WRITE(unit=logfile,fmt=*) Mulliken_keyw, " = ", Mulliken
    WRITE(unit=logfile,fmt=*) EStep_keyw, " = ", EStep
    WRITE(unit=logfile,fmt=*) DOSEnergy_keyw, " = ", DOSEnergy
    WRITE(unit=logfile,fmt=*) EW1_keyw, " = ", EW1
    WRITE(unit=logfile,fmt=*) EW2_keyw, " = ", EW2
    WRITE(unit=logfile,fmt=*) LDOS_keyw, " = ", LDOSOutput
    WRITE(unit=logfile,fmt=*) LDOS_Beg_keyw, " = ", LDOS_Beg
    WRITE(unit=logfile,fmt=*) LDOS_End_keyw, " = ", LDOS_End
    WRITE(unit=logfile,fmt=*) RedTransmB_keyw, " = ",RedTransmB
    WRITE(unit=logfile,fmt=*) RedTransmE_keyw, " = ",RedTransmE
    WRITE(unit=logfile,fmt=*) NChannels_keyw, " = ", NChannels
    WRITE(unit=logfile,fmt=*) LeadDOS_keyw, " = ", LeadDOS
    WRITE(unit=logfile,fmt=*) LeadBands_keyw, " = ", LeadBands
    WRITE(unit=logfile,fmt=*) PBinary_keyw, " = ", PBinary
    WRITE(unit=logfile,fmt=*) PrtHatom_keyw, " = ", PrtHatom

    IF (NAtomEl(1)/=0 .and. (NAtomEl(2)==0.and.ElType(2)/='GHOST'.and.ElType(2)/='1DLEAD')) THEN
       print *, 'Bad specification of number of electrode atoms'
       stop
    ELSE IF (NAtomEl(2)/=0 .and. (NAtomEl(1)==0.and.ElType(1)/='GHOST'.and.ElType(1)/='1DLEAD')) THEN
       print *, 'Bad specification of number of electrode atoms'
       stop
    ELSE IF ((NAtomEl(1)/=0 .and. NEmbed(1)/=0 .and. NAtomEl(1) < NEmbed(1)) .or. (NAtomEl(2)/=0 .and. NEmbed(2)/=0 .and. NAtomEl(2) < NEmbed(2))) THEN
       print *, 'Bad specification of number of electrode atoms'
       stop
    ELSE
       continue
    END IF

  END SUBROUTINE write_parameters

END MODULE parameters
