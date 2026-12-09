CMAKE_MINIMUM_REQUIRED (VERSION 3.19 FATAL_ERROR)

PROJECT(cosmicRate)
#list(APPEND CMAKE_PREFIX_PATH "/opt/homebrew/Cellar/root/6.36.02")
FIND_PACKAGE(ROOT REQUIRED COMPONENTS RIO ROOTDataFrame ROOTVecOps)
FIND_PACKAGE(CLHEP REQUIRED)
#FIND_PACKAGE(TBB REQUIRED)


FIND_PACKAGE(nlohmann_json 3.6.1 REQUIRED)

ADD_LIBRARY(cosmicRate SHARED)
TARGET_SOURCES(cosmicRate PRIVATE
  Defines.cc
#  EventWide.cc
  EventWide2025.cc
#  truthEventWide2025.cc
  #  EventWide_Plane.cc
#  EventWideTruthPDG.cc
#  EventWideTrackPID.cc
#  EventWideTruthPDG_Plane.cc
#  EventWide_unprocessed.cc
)

ROOT_GENERATE_DICTIONARY(cosmicRateDict
    # List all headers with classes you want in the dictionary
    TrackEvent.hh
    # Add more headers as needed
    LINKDEF LinkDef.h
)



TARGET_SOURCES(cosmicRate PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/cosmicRateDict.cxx)

#define _GLIBCXX_USE_CXX11_ABI 0


TARGET_INCLUDE_DIRECTORIES(cosmicRate PRIVATE ${ROOT_INCLUDE_DIRS} ${CMAKE_CURRENT_SOURCE_DIR} src)
TARGET_LINK_LIBRARIES(cosmicRate PRIVATE nlohmann_json::nlohmann_json CLHEP::Vector ${ROOT_LIBRARIES})
#target_link_libraries(cosmicRate PRIVATE TBB::tbb)

#crvModuleInefficiencies


#ADD_EXECUTABLE(crvRates)
#TARGET_SOURCES(crvRates PRIVATE crvRates.cc)
#TARGET_LINK_LIBRARIES(crvRates cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRates PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvRatesNewDef)
#TARGET_SOURCES(crvRatesNewDef PRIVATE crvRatesNewDef.cc)
#TARGET_LINK_LIBRARIES(crvRatesNewDef cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRatesNewDef PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvModuleInefficiencies)
#TARGET_SOURCES(crvModuleInefficiencies PRIVATE crvModuleInefficiencies.cc)
#TARGET_LINK_LIBRARIES(crvModuleInefficiencies cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvModuleInefficiencies PRIVATE ${ROOT_INCLUDE_DIRS})


#make_optimization_ntuples_configurable_Version2
ADD_EXECUTABLE(make_optimization_ntuples_configurable_Version2)
TARGET_SOURCES(make_optimization_ntuples_configurable_Version2 PRIVATE make_optimization_ntuples_configurable_Version2.cc)
TARGET_LINK_LIBRARIES(make_optimization_ntuples_configurable_Version2 cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
TARGET_INCLUDE_DIRECTORIES(make_optimization_ntuples_configurable_Version2 PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(truthPDGEventWide_all)
#TARGET_SOURCES(truthPDGEventWide_all PRIVATE truthPDGEventWide_all.cc)
#TARGET_LINK_LIBRARIES(truthPDGEventWide_all cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(truthPDGEventWide_all PRIVATE ${ROOT_INCLUDE_DIRS})

ADD_EXECUTABLE(truthPDGEventWide_all_2025)
TARGET_SOURCES(truthPDGEventWide_all_2025 PRIVATE truthPDGEventWide_all_2025.cc)
TARGET_LINK_LIBRARIES(truthPDGEventWide_all_2025 cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
TARGET_INCLUDE_DIRECTORIES(truthPDGEventWide_all_2025 PRIVATE ${ROOT_INCLUDE_DIRS})


#plot_upper_and_lower_plane
ADD_EXECUTABLE(plot_upper_and_lower_plane)
TARGET_SOURCES(plot_upper_and_lower_plane PRIVATE plot_upper_and_lower_plane.cc)
TARGET_LINK_LIBRARIES(plot_upper_and_lower_plane cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
TARGET_INCLUDE_DIRECTORIES(plot_upper_and_lower_plane PRIVATE ${ROOT_INCLUDE_DIRS})


#efficiencyMTMulti.cc
#ADD_EXECUTABLE(efficiencyMTMulti)
#TARGET_SOURCES(efficiencyMTMulti PRIVATE efficiencyMTMulti.cc)
#TARGET_LINK_LIBRARIES(efficiencyMTMulti cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(efficiencyMTMulti PRIVATE ${ROOT_INCLUDE_DIRS})



#ADD_EXECUTABLE(truthPDGtruthEventWide_all_2025)
#TARGET_SOURCES(truthPDGtruthEventWide_all_2025 PRIVATE truthPDGtruthEventWide_all_2025.cc)
#TARGET_LINK_LIBRARIES(truthPDGtruthEventWide_all_2025 cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(truthPDGtruthEventWide_all_2025 PRIVATE ${ROOT_INCLUDE_DIRS})

#crvDeadTimeContributions_trigger_coinc_standard2_all_2025_coinc_cuts.cc


#ADD_EXECUTABLE(crvDeadTimeContributions_all)
#TARGET_SOURCES(crvDeadTimeContributions_all PRIVATE crvDeadTimeContributions_all.cc)
#TARGET_LINK_LIBRARIES(crvDeadTimeContributions_all cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvDeadTimeContributions_all PRIVATE ${ROOT_INCLUDE_DIRS})

#crvRatesNewDef.cc


#ADD_EXECUTABLE(crvRatesNewStandardDefRun1)
#TARGET_SOURCES(crvRatesNewStandardDefRun1 PRIVATE crvRatesNewStandardDefRun1.cc)
#TARGET_LINK_LIBRARIES(crvRatesNewStandardDefRun1 cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRatesNewStandardDefRun1 PRIVATE ${ROOT_INCLUDE_DIRS})


#ADD_EXECUTABLE(crvRatesNewStandardDefRun1a)
#TARGET_SOURCES(crvRatesNewStandardDefRun1a PRIVATE crvRatesNewStandardDefRun1a.cc)
#TARGET_LINK_LIBRARIES(crvRatesNewStandardDefRun1a cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRatesNewStandardDefRun1a PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(plotPEs)
#TARGET_SOURCES(plotPEs PRIVATE plotPEs.cc)
#TARGET_LINK_LIBRARIES(plotPEs cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(plotPEs PRIVATE ${ROOT_INCLUDE_DIRS})

#crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts
#ADD_EXECUTABLE(crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts_aw)
#TARGET_SOURCES(crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts_aw PRIVATE crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts_aw.cc)
#TARGET_LINK_LIBRARIES(crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts_aw cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvDeadTimeContributions_trigger_coinc_standard2_all_coinc_cuts_aw PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvDeadTimeContributions_trigger_coinc_standard4_all_coinc_cuts_aw)
#TARGET_SOURCES(crvDeadTimeContributions_trigger_coinc_standard4_all_coinc_cuts_aw PRIVATE crvDeadTimeContributions_trigger_coinc_standard4_all_coinc_cuts_aw.cc)
#TARGET_LINK_LIBRARIES(crvDeadTimeContributions_trigger_coinc_standard4_all_coinc_cuts_aw cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvDeadTimeContributions_trigger_coinc_standard4_all_coinc_cuts_aw PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvDeadTimeContributions_trigger_coinc_natalie_all_coinc_cuts_aw)
#TARGET_SOURCES(crvDeadTimeContributions_trigger_coinc_natalie_all_coinc_cuts_aw PRIVATE crvDeadTimeContributions_trigger_coinc_natalie_all_coinc_cuts_aw.cc)
#TARGET_LINK_LIBRARIES(crvDeadTimeContributions_trigger_coinc_natalie_all_coinc_cuts_aw cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvDeadTimeContributions_trigger_coinc_natalie_all_coinc_cuts_aw PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(crvRatesComprehensive)
#TARGET_SOURCES(crvRatesComprehensive PRIVATE crvRatesComprehensive.cc)
#TARGET_LINK_LIBRARIES(crvRatesComprehensive cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvRatesComprehensive PRIVATE ${ROOT_INCLUDE_DIRS})

#crvSectorInefficiencies.cc

#ADD_EXECUTABLE(crvSectorInefficiencies)
#TARGET_SOURCES(crvSectorInefficiencies PRIVATE crvSectorInefficiencies.cc)
#TARGET_LINK_LIBRARIES(crvSectorInefficiencies cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(crvSectorInefficiencies PRIVATE ${ROOT_INCLUDE_DIRS})


# multiThresholdEfficiency_fixed

#ADD_EXECUTABLE(multiThresholdEfficiency_fixed)
#TARGET_SOURCES(multiThresholdEfficiency_fixed PRIVATE multiThresholdEfficiency_fixed.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency_fixed cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency_fixed PRIVATE ${ROOT_INCLUDE_DIRS})


#ADD_EXECUTABLE(multiThresholdEfficiency_full_merged)
#TARGET_SOURCES(multiThresholdEfficiency_full_merged PRIVATE multiThresholdEfficiency_full_merged.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency_full_merged cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency_full_merged PRIVATE ${ROOT_INCLUDE_DIRS})


#ADD_EXECUTABLE(multiThresholdEfficiency_multi)
#TARGET_SOURCES(multiThresholdEfficiency_multi PRIVATE multiThresholdEfficiency_multi.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency_multi cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency_multi PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(multiThresholdEfficiency_multi_mcDtTheta)
#TARGET_SOURCES(multiThresholdEfficiency_multi_mcDtTheta PRIVATE multiThresholdEfficiency_multi_mcDtTheta.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency_multi_mcDtTheta cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency_multi_mcDtTheta PRIVATE ${ROOT_INCLUDE_DIRS})

#ADD_EXECUTABLE(multiThresholdEfficiency)
#TARGET_SOURCES(multiThresholdEfficiency PRIVATE multiThresholdEfficiency.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency PRIVATE ${ROOT_INCLUDE_DIRS})

#crvVarDists
#multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21.cc
#EADD_EXECUTABLE(multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21)
#T#ARGET_SOURCES(multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21 PRIVATE multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21.cc)
#TARGET_LINK_LIBRARIES(multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21 cosmicRate ${ROOT_LIBRARIES} ROOT::ROOTDataFrame)
#TARGET_INCLUDE_DIRECTORIES(multiThresholdEfficiency_multi_mcDtTheta_truthSplitMultiplicity_full_mergedUnique_Version21 PRIVATE ${ROOT_INCLUDE_DIRS})
