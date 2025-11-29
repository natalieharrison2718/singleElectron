#ifndef MU2E_NAMESPACE
#define MU2E_NAMESPACE
#include "RootVectors.hh"
#include "MCRelationship.hh"
#include <map>
namespace CLHEP {class Hep3Vector; }
#include <vector>
#include <array>
#include <string>
#include <functional>
#include "TH1F.h"
#include "TFile.h"
#include "Rtypes.h"
#include "Math/Vector2D.h"
#include "Math/Vector3D.h"
#include "Math/Vector4D.h"
#include "CLHEP/Vector/LorentzVector.h"
#include "CLHEP/Vector/ThreeVector.h"

using ROOT::Math::XYVectorF;
using ROOT::Math::XYZVectorF;
using ROOT::Math::XYZTVectorF;
using ROOT::Math::XYZVectorD;
using XYZTVectorD = ROOT::Math::LorentzVector<ROOT::Math::PxPyPzE4D <double> >;

namespace mu2e
{
  namespace GenVector {
    // provide translation from XYZ to CLHEP
    CLHEP::Hep3Vector Hep3Vec(XYZVectorF const& rvec);
    CLHEP::Hep3Vector Hep3Vec(XYZVectorD const& rvec);
    CLHEP::HepLorentzVector HepLorentzVec(XYZTVectorF const& rvec);
    CLHEP::HepLorentzVector HepLorentzVec(XYZTVectorD const& rvec);
    // z direction definition; this is missing from GenVector
    XYZVectorF const& ZDir();
  }
  
  namespace TrkTypes {
    // 2 ends of the straw readout
    static constexpr size_t NADC_MIN = 3; // number of ADC samples included in main packet
    static constexpr size_t NADC_PERPACKET = 12; // number of ADC samples in each additional packet
    static constexpr size_t NENDS = 2; // number of straw ends
    // typedefs used for tracker data structures
    typedef uint32_t TDCValue;
    typedef uint16_t TOTValue;
    typedef uint16_t ADCValue;
    typedef std::array<TDCValue,NENDS> TDCValues;
    typedef std::array<TOTValue,NENDS> TOTValues;
    typedef std::array<float,NENDS> TDCTimes;
    typedef std::array<float,NENDS> TOTTimes;
    typedef std::vector<ADCValue> ADCWaveform;
    // transient types used in simulation
    typedef std::vector<float> ADCVoltages;
    typedef std::vector<float> ADCTimes;
  }
  
  template < class Detail > class EnumToStringSparse : public Detail {
  public:
    
    typedef typename Detail::enum_type                       enum_type;
    typedef typename Detail::enum_type                       type;
    typedef std::map<typename Detail::enum_type,std::string> map_type;

    // See note 1.
    explicit EnumToStringSparse():_id(Detail::unknown){}

    explicit EnumToStringSparse( typename Detail::enum_type id): _id(id) {}

    explicit EnumToStringSparse( int id, bool unknownIsError=true ):
      _id(static_cast<typename Detail::enum_type>(id)){
      isValidOrThrow(id,unknownIsError);
    }

    explicit EnumToStringSparse ( std::string const& name,
                            bool throwIfUnknown=true,
                            bool throwIfUndefined=true):
      _id(findByName(name,throwIfUnknown,throwIfUndefined).id()){
    }

    // Accept compiler generated d'tor, copy c'tor and copy assignment.

    // One more assignment operator.
    EnumToStringSparse& operator=(typename Detail::enum_type c){
      _id = c;
      return *this;
    }

    // Accessors.
    typename Detail::enum_type id() const { return _id;}

    std::string const& name() const {

      // We checked for the validity of _id upon construction.  No need to check now.
      typename map_type::const_iterator value = Detail::names().find(_id);
      return value->second;
    }

    // Implicit conversion versions of the accessors.
    operator typename Detail::enum_type ()const{
      return _id;
    }

    operator std::string const& () const{
      return name();
    }

    // Comparisons.  See note 2.
    bool operator==(const EnumToStringSparse g) const{
      return ( _id == g._id );
    }

    bool operator==(const typename Detail::enum_type g) const{
      return ( _id == g );
    }

    // See note 3.
    static bool isValid( int id, bool unknownIsError=true ){

      typename Detail::enum_type cid = static_cast<typename Detail::enum_type>(id);
      typename map_type::const_iterator it = Detail::names().find(cid);

      if ( it == names().end() ) return false;

      return unknownIsError ? (cid !=Detail::unknown) : true;

    }

    static bool isValidOrThrow(int id, bool unknownIsError=true ){
      if ( !isValid(id,unknownIsError) ){
        std::ostringstream os;
        os << Detail::typeName() << " invalid enum value : " << id;
        throw std::out_of_range( os.str() );
        return false;
      }
      return true;
    }

    // Find an enum-value by its name; see note 3.
    static EnumToStringSparse findByName( std::string const& name,
                                    bool throwIfUnknown=true,
                                    bool throwIfUndefined=true ){

      map_type const& n = Detail::names();
      for ( typename map_type::const_iterator i=n.begin(), e=n.end();
            i != e; ++i ){
        if ( i->second == name ){
          if ( i->first == Detail::unknown && throwIfUnknown ){
            std::ostringstream os;
            os << Detail::typeName() << "::unknown is not allowed at this time";
            throw std::out_of_range( os.str() );
          }
          return EnumToStringSparse(i->first);
        }
      }

      // Did not find it;
      if ( throwIfUndefined ){
        std::ostringstream os;
        os << Detail::typeName() << " invalid enum name : " << name;
        throw std::out_of_range( os.str() );
      }

      return EnumToStringSparse();
    }

    // Tne number of names, including "unknown".
    static std::size_t size(){ return Detail::names().size(); }

    // Access the translation map.
    static map_type const& names() { return Detail::names(); }

    static void printAll( std::ostream& ost ){
      ost << "Defined enum values for " << Detail::typeName() << std::endl;
      for ( typename map_type::const_iterator i=names().begin(), e=names().end();
            i != e; ++i ){
        ost << std::setw(10) << i->first << " " << i->second << std::endl;
      }
    }

  private:

    typename Detail::enum_type _id;

  };

  template < class Detail >
  std::ostream& operator<<(std::ostream& ost,
                           const EnumToStringSparse<Detail> & id ){
    ost << "( "
        << id.id() << ": "
        << id.name()
        << " )";
    return ost;
  }

  template < class Detail >
  bool lessById( EnumToStringSparse<Detail> const& rhs, EnumToStringSparse<Detail> const& lhs ){
    return ( rhs.id() < lhs.id() );
  }

  template < class Detail >
  bool lessByName( EnumToStringSparse<Detail> const& rhs, EnumToStringSparse<Detail> const& lhs ){
    return ( rhs.name() < lhs.name() );
  }


  class CRVId{
  public:
    
    // taken from dynamic geometry
    constexpr static std::size_t nBars = 5504;
    constexpr static std::size_t nChanPerBar = 4;
    constexpr static std::size_t nSidesPerBar = 2;
    // some bars have only 2 SiPMs so this count is sparse
    constexpr static std::size_t nChannels = nBars*nChanPerBar;
    constexpr static std::size_t nLayers = 4;
    // not all the implied possible channels below are active
    // these are the dimensions of sparse containers
    constexpr static std::size_t nChanPerFEB = 64;
    constexpr static std::size_t nFEBPerROC = 25;
    constexpr static std::size_t nROC = 18;

    constexpr static std::size_t nChanPerFPGA = 16;
    constexpr static std::size_t nFPGAPerFEB = 4;
  };

  
  struct CrvHitInfoReco
  {
    int               sectorType =-1;   //CRV sector type
    XYZVectorF          pos; //average position of counters
    float             timeStart = -1; //first hit time
    float             timeEnd = -1;   //last hit time
    float             time = -1; // average hit time
    float             PEs = -1;   //total number of PEs for this cluster
    std::array<float, CRVId::nLayers> PEsPerLayer = {-1};  // PEs per layer for this cluster
    std::array<float, CRVId::nLayers * CRVId::nSidesPerBar> sidePEsPerLayer = {-1};// PEs per layer per side for this cluster
    int               nHits = -1;      //number of coincidence hits in this cluster
    int               nLayers = -1;      //number of coincidence layers in this cluster
    float             angle = -999;   //coincidence direction
    
    CrvHitInfoReco(){}
    CrvHitInfoReco(int sectorType, CLHEP::Hep3Vector hpos, float timeWindowStart, float timeWindowEnd, float timeAvg, float PEs, std::array<float, CRVId::nLayers> PEsPerLayer, std::array<float, CRVId::nLayers * CRVId::nSidesPerBar> sidePEsPerLayer, int nCoincidenceHits, int nCoincidenceLayers, float coincidenceAngle);
  };
  typedef std::vector<CrvHitInfoReco> CrvHitInfoRecoCollection;  //this is the reco vector which will be stored in the main TTree
  
  
  class SurfaceIdDetail {
    public:
      enum enum_type {
        unknown =-1,
        TT_Front=0, TT_Mid, TT_Back, TT_Inner, TT_Outer, // tracker VD equivalents
        DS_Front=80, DS_Back, DS_Inner, DS_Outer,
        IPA, OPA, TSDA, // Absorbers in the DS
        ST_Front=100,ST_Back, ST_Inner, ST_Outer, ST_Foils, ST_Wires, // stopping target bounding surfaces and components
        TCRV=200 // CRV test planes
      };

    static std::string const& typeName();
    static std::map<enum_type,std::string> const& names();
  };
  using SurfaceIdEnum = EnumToStringSparse<SurfaceIdDetail>;
  class SurfaceId {
    public:
      using enum_type = SurfaceIdDetail::enum_type;
      // copy the constructors
      SurfaceId() : index_(0) {}
      SurfaceId(std::string const& name, int index=0) : sid_(name), index_(index) {}
      SurfaceId(enum_type sid, int index=0) : sid_(sid), index_(index) {}

      // forward some accessors
      auto const& id() const { return sid_; }
      int index() const { return index_; }
      auto const& name() const { return sid_.name(); }

      bool indexMatch(SurfaceId const& other) const { return index_ == other.index_ || index_ < 0 || other.index_ < 0; }
      bool indexCompare(SurfaceId const& other) const { return index_<0 || other.index_ < 0 ? false : index_ < other.index_; }
      bool operator == (SurfaceId const& other ) const { return sid_ == other.sid_ && indexMatch(other) ; }
      bool operator != (SurfaceId const& other ) const { return sid_ != other.sid_ || !indexMatch(other) ; }
      bool operator < (SurfaceId const& other ) const { return sid_ == other.sid_ ? indexCompare(other) : sid_ < other.sid_; }
    private:
      SurfaceIdEnum sid_;
      int index_; // index.  Negative value is a wild card for matching
  };
  using SurfaceIdCollection = std::vector<SurfaceId>;
  // printout
  std::ostream& operator<<(std::ostream& ost, const SurfaceId& s );

  //typedef art::Assns<mu2e::KalSeed, mu2e::CrvCoincidenceCluster> BestCrvAssns;

  struct CaloClusterInfoMC {
    int nsim; // # of sim particles associated with this cluster
    float etot; // total true energy from all particles in this cluster
    float tavg; // average time over all particles
    float eprimary; // primary particle true energy in this cluster
    float tprimary; // primary particle average time
    MCRelationship prel; // relationship of the cluster primary particle to the event primary
    CaloClusterInfoMC() : nsim(0), etot(0.0), tavg(0.0), eprimary(0.0), tprimary(0.0){}
    void reset() { *this = CaloClusterInfoMC(); }
  };

  struct CentralHelixInfo {
    // central helix parameters
    float d0 = 0; // d0 parameter of this CentralHelix segment [mm], see Figure 1 of DocDB-46577
    float phi0 = 0; // phi0 parameter of this CentralHelix segment, see Figure 1 of DocDB-46577
    float omega = 0; // omega parameter of this CentralHelix segment, see Figure 1 of DocDB-46577
    float z0 = 0; // z0 parameter of this CentralHelix segment [mm], see Figure 1 of DocDB-46577
    float tanDip = 0; // tandip parameter of this CentralHelix segment, see Figure 1 of DocDB-46577
    float t0 = 0; // time of this CentralHelix segment [ns], see Figure 1 of DocDB-46577
    float d0err = 0; // uncertainty on d0 parameter of this CentralHelix segment [mm]
    float phi0err = 0; // uncertainty on phi0 parameter of this CentralHelix segment
    float omegaerr = 0; // uncertainty on omega parameter of this CentralHelix segment
    float z0err = 0; // uncertainty on z0 parameter of this CentralHelix segment [mm]
    float tanDiperr = 0; // uncertainty on tandip parameter of this CentralHelix segment
    float t0err = 0; // uncertainty on time of this CentralHelix segment [ns]
    float maxr = 0; // max radius (assuming geometric extrapolation).  This member is DEPRECATED in favor of explicit extrapolation to the OPA
    void reset() { *this = CentralHelixInfo(); }
  };

  /*
  struct CrvHitInfoMC
  {
    bool              valid = false;            //was an MC particle found that matches the coincidence triplets?
    int               pdgId = -1;            //PDG ID of this MC particle
    int               primaryPdgId = -1;     //PDG ID of the primary particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    float             primaryE = -1;         //energy of the primary particle of this MC particle
    XYZVectorF          primary;   //starting point of the primary particle of this MC particle
      int               parentPdgId = -1;     //PDG ID of the parent particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    float             parentE = -1;         //energy of the parent particle of this MC particle
    XYZVectorF          parent;   //starting point of the parent particle of this MC particle
    int               gparentPdgId = -1;     //PDG ID of the gparent particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    float             gparentE = -1;         //energy of the gparent particle of this MC particle
    XYZVectorF          gparent;   //starting point of the gparent particle of this MC particle
    XYZVectorF          pos;    //position of the MC particle when it "created" the first StepPointMC
    float             time = -1;             //time of the MC particle when it "created" the first StepPointMC
    float             depositedEnergy = -1;  //total energy deposited for this cluster (not just for this track)
    CrvHitInfoMC(){}
    CrvHitInfoMC(bool valid, int pdgId,
        int primaryPdgId, float primaryE, CLHEP::Hep3Vector primaryPos,
        int parentPdgId, float parentE, CLHEP::Hep3Vector parentPos,
        int gparentPdgId, float gparentE, CLHEP::Hep3Vector gparentPos,
        CLHEP::Hep3Vector pos, float time, float depositedEnergy);
  };
  typedef std::vector<CrvHitInfoMC>   CrvHitInfoMCCollection;    //this is the MC vector which will be stored in the main TTree

   struct CrvHitInfoReco
  {
    int               sectorType =-1;   //CRV sector type
    XYZVectorF          pos; //average position of counters
    float             timeStart = -1; //first hit time
    float             timeEnd = -1;   //last hit time
    float             time = -1; // average hit time
    float             PEs = -1;   //total number of PEs for this cluster
    std::array<float, CRVId::nLayers> PEsPerLayer = {-1};  // PEs per layer for this cluster
    int               nHits = -1;      //number of coincidence hits in this cluster
    int               nLayers = -1;      //number of coincidence layers in this cluster
    float             angle = -999;   //coincidence direction
  
    CrvHitInfoReco(){}
    CrvHitInfoReco(int sectorType, CLHEP::Hep3Vector hpos, float timeWindowStart, float timeWindowEnd, float timeAvg, float PEs, std::array<float, CRVId::nLayers> PEsPerLayer, int nCoincidenceHits, int nCoincidenceLayers, float coincidenceAngle);
  };
  typedef std::vector<CrvHitInfoReco> CrvHitInfoRecoCollection;  //this is the reco vector which will be stored in the main TTree

  class CrvInfoHelper
  {
  public:
    
    CrvInfoHelper() {}
    
    void FillCrvHitInfoCollections(
				   art::Handle<CrvCoincidenceClusterCollection> const& crvCoincidences,
				   art::Handle<CrvCoincidenceClusterMCCollection> const& crvCoincidencesMC,
				   art::Handle<CrvRecoPulseCollection> const& crvRecoPulses,
				   art::Handle<CrvStepCollection> const& crvSteps,
				   art::Handle<MCTrajectoryCollection> const& mcTrajectories,
				   CrvHitInfoRecoCollection &recoInfo, CrvHitInfoMCCollection &MCInfo,
				   CrvSummaryReco &recoSummary, CrvSummaryMC &MCSummary,
				   CrvPlaneInfoMCCollection &MCInfoPlane, double crvPlaneY);
    
    void FillCrvPulseInfoCollections(
				     art::Handle<CrvRecoPulseCollection> const& crvRecoPulses,
				     art::Handle<CrvDigiMCCollection> const& crvDigiMCs,
				     CrvPulseInfoRecoCollection &recoInfo, CrvHitInfoMCCollection &MCInfo);
    
    void FillCrvDigiInfoCollections(
          art::Handle<CrvRecoPulseCollection> const& crvRecoPulses,
          art::Handle<CrvDigiCollection> const& crvDigis,
          CrvWaveformInfoCollection &digiInfo);
    
  private:
    static const art::Ptr<SimParticle> &FindPrimaryParticle(const art::Ptr<SimParticle> &simParticle)
    {
      return simParticle->hasParent() ? FindPrimaryParticle(simParticle->parent()) : simParticle;
    }
    static const SimParticle &FindPrimaryParticle(const SimParticle &simParticle)
    {
      return simParticle.hasParent() ? *FindPrimaryParticle(simParticle.parent()) : simParticle;
    }
    static const art::Ptr<SimParticle> &FindParentParticle(const art::Ptr<SimParticle> &simParticle)
    {
      return simParticle->hasParent() ? simParticle->parent() : simParticle;
    }
    static const art::Ptr<SimParticle> &FindGParentParticle(const art::Ptr<SimParticle> &simParticle)
    {
      const art::Ptr<SimParticle> &parentParticle = simParticle->hasParent() ? simParticle->parent() : simParticle;
      return parentParticle->hasParent() ? parentParticle->parent() : parentParticle;
    }  
    static const std::map<int,int> GetSiPMMap(GeomHandle<CosmicRayShield> &CRS) // Helper function for FillCrvDigiInfoCollections and FillCrvPulseInfoCollections
    {
      // Create SiPM map to extract sequantial SiPM IDs
      const std::vector<std::shared_ptr<CRSScintillatorBar> > &counters = CRS->getAllCRSScintillatorBars();
        std::vector<std::shared_ptr<CRSScintillatorBar> >::const_iterator iter;
        int iSiPM = 0;
        std::map<int,int> sipm_map;
	for(iter=counters.begin(); iter!=counters.end(); iter++)
	  {
	    const CRSScintillatorBarIndex &barIndex = (*iter)->index();
	    for(size_t SiPM=0; SiPM<CRVId::nChanPerBar; SiPM++)
	      {
		if(!(*iter)->getBarDetail().hasCMB(SiPM%2)) continue;
		sipm_map[barIndex.asInt()*CRVId::nChanPerBar + SiPM] = iSiPM;
		iSiPM++;
	      }
	  }
        return sipm_map;
    }
    static const int _trajectorySimParticleId = 300001;  //only temporarily here for some tests
  };
  
  struct CrvPlaneInfoMC
  {
    int    pdgId = -1;            //PDG ID of this MC particle
    int    primaryPdgId = -1;     //PDG ID of the primary particle of this MC particle
    float  primaryE = -1;         //energy of the primary particle of this MC particle
    XYZVectorF  primary;           //starting point of the primary particle of this MC particle
    XYZVectorF pos;               //position of the MC particle when it crosses the xz plane of CRV-T
    XYZVectorF dir;             //direction of the MC particle when it crosses the xz plane of CRV-T
        float  time = -1;             //time of the MC particle when it crosses the xz plane of CRV-T
    float  kineticEnergy = -1;    //time of the MC particle when it crosses the xz plane of CRV-T
    int    dataSource = -1;       //temporary variable; will be removed (1...data from stepPointMCs, 2...data from trajectory extrapolation)
    CrvPlaneInfoMC(){}
    CrvPlaneInfoMC(int pdgId, int primaryPdgId, float primaryE, CLHEP::Hep3Vector primaryPos,
        CLHEP::Hep3Vector ppos, CLHEP::Hep3Vector pdir, float time, float kineticEnergy, int dataSource);
  };

  

  struct CrvPulseInfoReco   //information about CRV reco pulses
  {

    XYZVectorF pos;           //average position of counters
    int    barId = -1;           //CRV counter ID
    int    sectorId = -1;        //CRV sector ID
    int    SiPMId = -1;          //SiPMId number
    int    PEs = -1;             //PEs using pulse integral
    int    PEsPulseHeight = -1;  //PEs using pulse height
       float  pulseHeight = -1;     //Pulse height
    float  pulseBeta = -1;       //Pulse beta
    float  pulseFitChi2 = -1;    //Pulse Fit chi2
    float  time = -1;            //Time

    CrvPulseInfoReco(){}
    CrvPulseInfoReco(CLHEP::Hep3Vector ppos, int barId, int sectorId, int SiPMId, int PEs, int PEsPulseHeight, float pulseHeight, float pulseBeta, float pulseFitChi2, float time);
  };

  */
  
  struct CrvSummaryMC
  {
    double   totalEnergyDeposited = -1;
    double   minPathLayer = -1;
    double   maxPathLayer = -1;
    int      nHitCounters = -1;
    XYZVectorF pos;   //position of the first MC particle in CRV
     int      sectorNumber = -1; //CRV sector number of the first MC particle in CR
    int      sectorType = -1;   //CRV sector type of the first MC particle in CRV
    int      pdgId = -1;           //PDG ID of the first MC particle in CRV

    CrvSummaryMC(){}
    CrvSummaryMC(double totalEnergyDeposited, double minPathLayer,  double maxPathLayer, int nHitCounters, CLHEP::Hep3Vector ppos, int sectorNumber, int sectorType, int pdgId) ;
  };

  struct CrvSummaryReco
  {
    int totalPEs = -1;
    int nHitCounters = -1;
    CrvSummaryReco(){}
    CrvSummaryReco(int totalPEs, int nHitCounters) :
      totalPEs(totalPEs),
      nHitCounters(nHitCounters)
    {}
  };
  
  struct CrvWaveformInfo   //information about CRV waveforms
  {
    float adc = -1;
    float time = -1;
    int   SiPMId = -1;
    CrvWaveformInfo(){}
    CrvWaveformInfo(float adc, float time, int SiPMId) :
      adc(adc),
      time(time),
      SiPMId(SiPMId)
    {}
  };

  struct HelixInfo {
    int nch = -1; // number of combo hits potentially used for this helix
    int ncha = -1; // number of combo hits that are not "outliers"
    int nsh = -1; // number of straw hits in the combo hits potentially used for this helix
    int nsha = -1; // number of straw hits in the combo hits that are not "outliers"
    int flag = -1; // flag for algorithm used (TPR = 0, CPR = 1, APR = 2, MPR = 3)
    float t0err = -1; // uncertainty on time
    float mom = -1; // momentum
    float chi2xy = -1; // squared sum of the hit residuals wrt the XY plane normalized by the degree of freedom
    float chi2fz = -1; // squared sum of the hit residuals wrt the ZPhi plane normalized by the degree of freedom
    float ecalo = -1; // energy deposited in calo cluster
    void reset() { *this = HelixInfo(); }
  };

  struct HitCount {
    int nsd = 0; // number of Straw digis
    int nesel = 0; // number of StrawHits flaged as passing energy deposition cuts
    int nrsel = 0; // number of StrawHits flaged as passing radius cuts
    int ntsel = 0; // number of StrawHits flaged as passing  time cuts
    int nbkg = 0; // number of StrawHits flaged as produced by low-energy electrons (Compton electrons)
    void reset() {*this = HitCount(); }
  };

  struct KinematicLineInfo {
    float d0 = 0; // d0 parameter of this KinematicLine segment, see Figure 1 of DocDB-46577
    float phi0 = 0; // phi0 parameter of this KinematicLine segment, see Figure 1 of DocDB-46577
    float z0 = 0; // z0 parameter of this KinematicLine segment, see Figure 1 of DocDB-46577
    float theta = 0; // theta parameter of this KinematicLine segment, see Figure 1 of DocDB-46577
    float mom = 0; // momentum of this KinematicLine segment, see Figure 1 of DocDB-46577
    float t0 = 0; // time of this KinematicLine segment, see Figure 1 of DocDB-46577
    float d0err = 0; // uncertainty on the d0 parameter of this KinematicLine segment
    float phi0err = 0; // uncertainty on the phi0 parameter of this KinematicLine segment
    float z0err = 0; // uncertainty on the z0 parameter of this KinematicLine segment
    float thetaerr = 0; // uncertainty on the theta parameter of this KinematicLine segment
    float momerr = 0; // uncertainty on the momentum of this KinematicLine segment
    float t0err = 0; // uncertainty on the time of this KinematicLine segment
    void reset() { *this = KinematicLineInfo(); }
  };

    struct LoopHelixInfo {
    //  These members are deprecated
    // in favor of explicit extrapolation to the OPA
    float maxr = 0; // max radius (assuming geometric extrapolation) [mm] DEPRECATED
    float d0 = 0; // d0 (unsigned!) [mm]  DEPRECATED
    float tanDip = 0; // tanDip  DEPRECATED
    // loop helix parameters
    float rad = 0; // transverse radius of this LoopHelix segment [mm], see Figure 1 of DocDB-46577
    float lam = 0; // longitudiinal wavelength of this LoopHelix segment [mm], see Figure 1 of DocDB-46577
    float cx = 0; // x-position of the center of this LoopHelix segment [mm], see Figure 1 of DocDB-46577
    float cy = 0; // y-position of the center of this LoopHelix segment [mm], see Figure 1 of DocDB-46577
    float phi0 = 0; // phi0 parameter of this LoopHelix sgement, see Figure 1 of DocDB-46577
    float t0 = 0; // time of this LoopHelix segment [ns]
      float raderr = 0; // uncertainty on transverse radius [mm]
    float lamerr = 0; // uncertainty on longitudinal wavelength [mm]
    float cxerr = 0; // uncertainty on x-position of the center [mm]
    float cyerr = 0; // uncertainty on y-position of the center [mm]
    float phi0err = 0; // uncertainty on phi0 parameter
    float t0err = 0; // uncertainty on time parameter [ns]
    void reset() { *this = LoopHelixInfo(); }
  };

    struct MCStepInfo {
    int vid=-1; // volume Id or VirtualDetector Id of this step
    int sid=-1; // matching IntersectionInfo SurfaceId
    int iinter=-1; // matching IntersectionInfo index
    float time = 0;  // time of this step WRT MC primary proton (ns)
    float de = 0; // energy deposit through this step (MeV)
    float dp = 0; // momentum magnitude change throw this step (MeV/c)
    bool early = false;
    bool late = false; // flag if this is the earliest or latest step
    XYZVectorF mom; // particle momentum at the start of this step
    XYZVectorF pos;  // particle position at the start of this step
    void reset() {*this = MCStepInfo(); }
    bool valid() { return vid>=0; }
  };

   struct MCStepSummaryInfo {
    unsigned nsteps = 0; // number of indivdual steps
    float ftime = 1e15;  // time of the first step WRT MC primary proton (ns)
    float ltime = -1e15;  // time of the last step WRT MC primary proton (ns)
    float de = 0; // sum energy deposit through these steps (MeV)
    float dp = 0; // sum momentum magnitude change through this step (MeV/c)
    void reset() {*this = MCStepSummaryInfo(); }

         void addStep(MCStepInfo const& mcsi) {
      nsteps++;
      ftime = std::min(ftime,mcsi.time);
      ltime = std::max(ltime,mcsi.time);
      de += mcsi.de;
      dp += mcsi.dp;
    }
  };

  struct MVAResultInfo {
    bool valid = false; // whether this information is valid or not
    float result = -1.0; // the numerical result of the MVA
    void reset() { *this = MVAResultInfo(); }
  };

  struct RecoQualInfo {
    static const int MAX_QUALS = 50;

    RecoQualInfo() {
      n_quals = 0;
      reset();
    }

    const std::string leafname(std::vector<std::string> labels) {
      std::string leaves = "nquals/I:";
      for (std::vector<std::string>::const_iterator i_label = labels.begin(); i_label != labels.end(); ++i_label) {
        leaves += *i_label + "/F:" + *i_label + "Calib/F";
        if (i_label != labels.end()-1) {
          leaves += ":";
        }
      }
      n_quals = labels.size()*2;
      return leaves;
    }

        const std::vector<std::string> leafnames(std::vector<std::string> labels) {
      std::vector<std::string> leaves;
      for (std::vector<std::string>::const_iterator i_label = labels.begin(); i_label != labels.end(); ++i_label) {
        leaves.push_back(*i_label);
        leaves.push_back((*i_label)+"Calib");
      }
      n_quals = labels.size()*2;
      return leaves;
    }

       void setQuals(const std::vector<float>& qualsAndCalibs) {
      for (unsigned int i_qual = 0; i_qual < qualsAndCalibs.size(); ++i_qual) {
        _qualsAndCalibs[i_qual] = qualsAndCalibs.at(i_qual);
      }
    }

    void reset() {
      for (auto& i_qualAndCalib : _qualsAndCalibs) {
        i_qualAndCalib = -1.0;
      }
    }

    int n_quals;
    float _qualsAndCalibs[MAX_QUALS];
  };

  
  struct SimInfo {
    bool valid = false; // true/false as to whether the data is valid
    int nhits = -1; // number of matched hits in the track generated by this particle
    int nactive = -1; // number of active matched hits in the track generated by this particle
    int rank = -1; // rank of this particle, by # of associated hits
    int pdg = -1; // true PDG code
    int startCode = -1; // creation process code
    int stopCode = -1; // stop process code
    int gen = -1; // generator code
    float time = -1.0;  // Origin time of the SimParticle [ns]
    int index; // index into the SimInfo vector
     XYZVectorF mom = XYZVectorF();  // origin momentumof the SimParticle [MeV/c]
    XYZVectorF pos = XYZVectorF();  // origin position of the SimParticle [mm, in detector coords]
    XYZVectorF endmom = XYZVectorF();  // end momentumof the SimParticle [MeV/c]
    XYZVectorF endpos = XYZVectorF();  // end position of the SimParticle [mm, in detector coords]
    MCRelationship prirel = MCRelationship(); // relationship to the event primary particles
    MCRelationship trkrel = MCRelationship(); // relationship to the particle that created hits in the track
    void reset() { *this = SimInfo(); }
  };

  class SurfaceStep;
  struct SurfaceStepInfo {
    int sid=-1; // SurfaceId
    int sindex=-1; // Surface index
    float time = 0;  // time the particle enters this component the WRT MC primary proton (ns)
    float edep = 0; // total energy loss through this detector component (MeV)
    float path = 0; // path length take through this detector component (mm)
    XYZVectorF pos;  // particle position at the middle of this step in Detector Coordinates (mm)
    XYZVectorF mom;  // particle momentum at the start of this step (MeV)
    SurfaceStepInfo (const SurfaceStep ss); // construct from a SurfaceStep
    SurfaceStepInfo () {}
  };

  struct TrkCaloHitInfo {
    bool active = false;   // is this hit used in the track?
    int did = -1; // disk ID
    XYZVectorF poca; // Position of Point Of Closest Approach (POCA)
    XYZVectorF mom; // Track momentum vector at Point Of Closest Approach (POCA)
    float cdepth = -1000.0; // depth along crystal from Point of Closest Approach (POCA) to the SiPM
    float trkdepth = -1000.0; // depth projected along the track
    float dphidot = -1000.0; //  cosine of relative azimuth between momentum and Point of Closest Approach (POCA)
    float doca = -1000.0; // distance of closest approach (DOCA) of this hit
    float dt = -1000.0; // time difference between track and calorimeter [ns]
    float ptoca = -1000.0; // unbiased particle time of closest approach at point of closest approach
    float tocavar = -1000.0; // unbiased variance on time of closest approach
    float tresid = -1000.0; // unbiased time residual
       float tresidmvar= -1000.0; // measurement variance on unbiased time residual
    float tresidpvar= -1000.0; // parameter variance on unbiased time residual
    float ctime = -1000.0; // cluster time [ns] (from CaloCluster reconstruction)
    float ctimeerr = -1000.0; // uncertainty on cluster time [ns]  (from CaloCluster reconstruction)
    float csize = -1000.0; // the size of the cluster (from CaloCluster reconstruction)
    float edep = -1000.0; // energy deposited [MeV/c] (from CaloCluster reconstruction)
    float edeperr = -1000.0;    // uncertainty on energy deposited [MeV/c] (from CaloCluster reconstruction)
    void reset() { *this = TrkCaloHitInfo(); }
  };

  struct TrkCount {
    static const int MAX_COUNTS = 50;
    //    int _ncounts;
    int _counts[MAX_COUNTS]; // number of tracks in collection
    //    int _overlaps[MAX_COUNTS]; // number of shared hits between candidate track and this track

    int _nde = 0; // number of downstreameMinus tracks
    int _nue = 0; // number of upstreameMinus tracks
    int _ndm = 0; // number of downstreammuMinus tracks
    int _ndec = 0; // Number of calo clusters matched to the best dem track.
    int _ndeo = 0; // number of shared hits between primary and next-best track
    int _ndmo = 0; // number of shared hits between primary and muon-fit track
    void reset() { *this = TrkCount(); }
  };

  struct TrkInfo {
    int status = -1; // Kalman fit status
    int goodfit = 0; // true if fit is geometrically consistent
    int seedalg = -1; // pattern recognition algorithm used
    int fitalg = -1; // final fit algorithm used
    int pdg = 0;   // PDG code of particle assumed in fit
    int nhits = 0;     // number of hits associated to this track
    int ndof = 0;      // number of degrees of freedom in the fit
    int nactive = 0;   // number of hits actually used in the fit ("active")
    int ndouble = 0; // number of double-hit panels
    int ndactive = 0; // number of active double-hit panels
    int nplanes = 0; // number of planes hit
    int planespan = 0; // number of planes between first and last plane
    int nnullambig = 0;  // number of hits without any left/right ambiguity assigned
    int nmat = 0; // number of materials (straws) assigned to the fit
    int nmatactive = 0; // number materials (straw) assigned to and used in the fit
    int nesel = 0; // number of active hits passing energy selection
    int nrsel = 0; // number of active hits passing radius selection
    int ntsel = 0; // number of active hits passing time selection
    int nbkg = 0; // number of active hits passing background selection
    int nsel = 0; // number of active hits passing all selections
    
    int nseg =0;     // number of trajectory segments
    int nipaup = 0; // number of upstream IPA intersections
    int nipadown = 0; // number of downstream IPA intersections
    int nstup = 0; // number of upstream stopping target foil intersections
    int nstdown = 0; // number of downstream stopping target foil intersections
    bool tsdainter = false; // does track intersect the TSDA?
    bool opainter = false; // does track intersect the OPA?
    int firststinter=-1; // first intersection with a stopping target foil
    float chisq =-1;   // Kalman fit chisquared
    float fitcon =-1;  // Kalman fit chisqured consistency
    float radlen;  // total radiation length of (active) material crossed by this particle inside the tracker
    float firsthit = 0; // first hit (time or distance)
    float lasthit = 0;  // last hit (time or distance)
    float maxgap = -1; // maximum gap between active hits in fit trajectory [mm]
    float avggap = -1; // average gap between active hits in fit trajectory [mm]
    float avgedep = 0; // average energy deposit of active hits [MeV/c]
    
    void reset() { *this = TrkInfo(); }
  };

  
  struct TrkInfoMC {
    bool valid = false; // whether this information is valid or not (for example, if the MC particle was compressed away in a prior stage, then this would be invalid)
    int ndigi = 0; // number of true straw digitizations (both ends) generated by the primary particle
    int ndigigood = 0; // number of true straw digitizations where the primary particle (not a delta-ray) crossed threshold
    int nhits = 0; // number of hits on the track that were generated by the primary particle
    int nactive = 0; // number of used hits on the track that were generated by the primary particle
    int nambig = 0; // number of true hits where the reconstruction assigned the correct left-right ambiguity
    int nipaup = 0; // number of upstream IPA surface steps
    int nipadown = 0; // number of downstream IPA surface steps
    int nstup = 0; // number of upstream stopping target foil surface steps
    int nstdown = 0; // number of downstream stopping target foil surface steps
        float maxr = 0.; // true max radius calculated using the LoopHelix constructor
    float rad = 0.; // true track parameter (radius), see LoopHelix
    float lam = 0.; // true track parameter (lambda), see LoopHelix
    float cx = 0.; // true track parameter (cx), see LoopHelix
    float cy = 0.; // true track parameter (cy), see LoopHelix
    float phi0 = 0.; // true track parameter (phi0), see LoopHelix
    float t0 = 0.; // true track parameter (time)

    void reset() { *this = TrkInfoMC(); }
  };

  /*
   struct TrkPIDInfo {
    float _tchpvars[TrkCaloHitPID::n_vars] = { -1000.0 };
    float _mvaout = -1;
    int _mvastat = -1;
// extrapolation radii to the disks; front and back
    float _diskfrad[2] = { -1000.0 }, _diskbrad[2] = { -1000.0 };

    // eventually add dE/dx PID FIXME!
    void reset() { *this = TrkPIDInfo(); }
  };
  */
   struct TrkSegInfo {

    XYZVectorF mom = XYZVectorF(); // momentum of the fit at this Surface
    XYZVectorF pos = XYZVectorF(); // position of the fit at this Surface
    double time = 0.0; // time of the fit at this Surface
    float dmom; // scalar momentum change in positive time direction
    float momerr = -1000;  // projected error on the scalar momentum
    bool inbounds = false; // was the intersection within the (literal) surface bounds?
    bool gap = false; // was the intersection in a piecewise trajectory gap?
    bool early = false; // is this the earliest intersection for this track?
    bool late = false; // is this the latest intersection for this track?
    int sid = SurfaceIdEnum::unknown; // SurfaceId of the intersected surface, see Offline/KinKalGeom/inc/SurfaceId.hh for definitions
    int sindex = 0; // index to the intersected surface (for multi-surface elements like StoppingTarget)
    void reset() { *this = TrkSegInfo(); }
  };

  struct TrkStrawHitInfo {
    int plane = 0, panel = 0, layer = 0, straw = 0;  // StrawId fields for the straw hit
    int state = 0;     // hit state, including activity and left-right ambiguity
    int algo = 0; // updater algorithm last used on this hit
    bool frozen = false; // was state frozen?
    bool usetot, usedriftdt, useabsdt, usendvar; // flags
    float bkgqual = -1.0, signqual = -1.0, driftqual = -1.0, chi2qual = -1.0; // hit state assignment quality
    int earlyend = 0; // which end had the early TDC
    float edep = -1.0 ;        // reco energy deposition
    float wdist = 0;       // raw hit U position
    float werr = -1.0;    // raw hit U position error estimate
    float tottdrift = 0; // TOT expressed as drift time
    TrkTypes::TDCTimes etime = {0,0};   // raw hit time at each end
    TrkTypes::TOTTimes  tot = {0,0};   // TOT times in ns from each end
    float ptoca = 0, stoca = 0;    // reference particle (sensor) time of closest approach (TOCA)
    float rdoca = 0, rdocavar = 0;   // reference (biased) DOCA from the track to the wire, signed by the angular momentum WRT the wire and the measurement end (and variance)
    float rdt = 0, rtocavar = -1.0;   // reference (biased) time difference (and variance) at POCA
    float udoca = 0, udocavar = -1.0; // unbiaed DOCA (and variance)
    float udt = 0, utocavar = -1.0;   // unbiased dt and variance
      float rupos = 0, uupos = 0; // POCA position along the straw WRT the straw middle
    float rdrift = 0, cdrift = 0, sderr = -1.0, uderr = -1.0, dvel = 0, lang = 0; // drift information
    float utresid = 0, utresidmvar = -1.0, utresidpvar = -1.0; // unbiased time residual and associated measurement and parameter variances
    float udresid = 0, udresidmvar = -1.0, udresidpvar = -1.0; // unbiased distance residual and associated measurement and parameter variances
    float rtresid = 0, rtresidmvar = -1.0, rtresidpvar = -1.0; // reference time residual and associated measurement and parameter variances
    float rdresid = 0, rdresidmvar = -1.0, rdresidpvar = -1.0; // reference distance residual and associated measurement and parameter variances
    float wdot = 0; // cosine of the angle between the track and wire
       XYZVectorF poca; // POCA
    float uwirephi = 0; // cylindrical phi around wire of uPOCA
    float ustrawdist = 0; // unsigned uDOCA to straw center
    float ustrawphi = 0; // cylindrical phi around straw center of uPOCA
    // not sure if we still want these
    bool dhit = false;
    bool dactive = false;
  };
    
  struct TrkStrawHitInfoMC {
    int pdg = -1;
    int gen = -1;
    int startCode = -1; // PDG particle code, generator code and process code of the particle which caused the electronics to cross threshold in simulation
    int ambig = -100;   // true left-right ambiguity = true angular momentum sign of the particle WRT the wire
    int earlyend = -1;   // true end of the early signal (cal =0 or HV=1)
    MCRelationship rel = MCRelationship::none; // relationship (same, mother, daughter, sibling, unrelated) of this particle to the particle generating most of the hits on this track
    float t0 = -1000.0;  // true time this particle passed closest to this wire
    float tdrift = -1000.0;  // true drift time
    float rdrift = -1000.0;  // true drift time
    float tprop = -1000.0;  // true signal propagation time
       float dist = -1000.0;  // true transverse distance between the cluster and the wire
    float doca = -1000.0;  // true transverse distance at POCA of the particle to the wire
    float len = -1000.0;   // true distance from the cluster to the straw center
    float edep = -1000.0;  // true energy deposit sum by trigger particles in the straw gas
    float mom = -1000.0;   // true particle momentum at the POCA
    float twdot = -1000.0; // dot product between track and wire directions
    float tau = -1000.0; // threshold cluster distance to the wire along the perpedicular particle path
    float cdist = -1000.0; // threshold cluster distance to the wire
    float phi = -1000.0; // cylindrical phi around wire of POCA
    float lang = -1000.0; // lorentz angle
    float strawdoca = -1000.0; // true transverse distance at POCA of the particle to the straw center
    float strawphi = -1000.0; // cylindrical phi around straw center of POCA
    XYZVectorF cpos; // threshold cluster position
  };

  struct TrkStrawMatInfo {
    bool active = false;    // was this material was used in the Kalman fit or not
    int plane = -1, panel = -1, layer = -1, straw = -1; // StrawId fields of the straw
    float doca = -1000.0;    // DOCA between the track fit and the wire
    float tlen = -1000.0;   // length along the helix of the POCA
    float dp  = -1000.0;      // momentum (energy) loss induced by this straw's material, including both entry and exit wall and the gas
    float radlen = -1000.0;  // radiation length of this straw's material seen by the track (including angular effects)
  };

struct CrvHitInfoMC  //information about the MC track which most likely caused the CRV coincidence triplets
  {
    Bool_t              valid = false;            //was an MC particle found that matches the coincidence triplets?
    Int_t               pdgId = -1;            //PDG ID of this MC particle
    Int_t               primaryPdgId = -1;     //PDG ID of the primary particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    Float_t             primaryE = -1;         //energy of the primary particle of this MC particle
    XYZVectorF          primary;   //starting point of the primary particle of this MC particle
    Int_t               parentPdgId = -1;     //PDG ID of the parent particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    Float_t             parentE = -1;         //energy of the parent particle of this MC particle
        XYZVectorF          parent;   //starting point of the parent particle of this MC particle
    Int_t               gparentPdgId = -1;     //PDG ID of the gparent particle of this MC particle (helps to determine whether it was a cosmic ray, etc.)
    Float_t             gparentE = -1;         //energy of the gparent particle of this MC particle
    XYZVectorF          gparent;   //starting point of the gparent particle of this MC particle
    XYZVectorF          pos;    //position of the MC particle when it "created" the first StepPointMC
    Float_t             time = -1;             //time of the MC particle when it "created" the first StepPointMC
    Float_t             depositedEnergy = -1;  //total energy deposited for this cluster (not just for this track)
    CrvHitInfoMC(){}
        CrvHitInfoMC(bool valid, int pdgId,
        int primaryPdgId, float primaryE, CLHEP::Hep3Vector primaryPos,
        int parentPdgId, float parentE, CLHEP::Hep3Vector parentPos,
        int gparentPdgId, float gparentE, CLHEP::Hep3Vector gparentPos,
        CLHEP::Hep3Vector pos, float time, float depositedEnergy) :
      valid(valid),
      pdgId(pdgId),
      primaryPdgId(primaryPdgId),
      primaryE(primaryE),
      primary(primaryPos),
      parentPdgId(parentPdgId),
      parentE(parentE),
            parent(parentPos),
      gparentPdgId(gparentPdgId),
      gparentE(gparentE),
      gparent(gparentPos),
      pos(pos),
      time(time),
      depositedEnergy(depositedEnergy)
    {}
  };

    typedef std::vector<CrvHitInfoMC>   CrvHitInfoMCCollection;    //this is the MC vector which will be stored in the main TTree

  
}
#endif
