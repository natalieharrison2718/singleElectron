// Do NOT change. Changes will be lost next time file is generated

#define R__DICTIONARY_FILENAME cosmicRateDict
#define R__NO_DEPRECATION

/*******************************************************************/
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#define G__DICTIONARY
#include "ROOT/RConfig.hxx"
#include "TClass.h"
#include "TDictAttributeMap.h"
#include "TInterpreter.h"
#include "TROOT.h"
#include "TBuffer.h"
#include "TMemberInspector.h"
#include "TInterpreter.h"
#include "TVirtualMutex.h"
#include "TError.h"

#ifndef G__ROOT
#define G__ROOT
#endif

#include "RtypesImp.h"
#include "TIsAProxy.h"
#include "TFileMergeInfo.h"
#include <algorithm>
#include "TCollectionProxyInfo.h"
/*******************************************************************/

#include "TDataMember.h"

// Header files passed as explicit arguments
#include "TrackEvent.hh"

// Header files passed via #pragma extra_include

// The generated code does not explicitly qualify STL entities
namespace std {} using namespace std;

namespace mu2e {
   namespace ROOTDict {
      inline ::ROOT::TGenericClassInfo *GenerateInitInstance();
      static TClass *mu2e_Dictionary();

      // Function generating the singleton type initializer
      inline ::ROOT::TGenericClassInfo *GenerateInitInstance()
      {
         static ::ROOT::TGenericClassInfo 
            instance("mu2e", 0 /*version*/, "MCRelationship.hh", 9,
                     ::ROOT::Internal::DefineBehavior((void*)nullptr,(void*)nullptr),
                     &mu2e_Dictionary, 0);
         return &instance;
      }
      // Insure that the inline function is _not_ optimized away by the compiler
      ::ROOT::TGenericClassInfo *(*_R__UNIQUE_DICT_(InitFunctionKeeper))() = &GenerateInitInstance;  
      // Static variable to force the class initialization
      static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstance(); R__UseDummy(_R__UNIQUE_DICT_(Init));

      // Dictionary for non-ClassDef classes
      static TClass *mu2e_Dictionary() {
         return GenerateInitInstance()->GetClass();
      }

   }
}

namespace ROOT {
   static TClass *mu2ecLcLMCRelationship_Dictionary();
   static void mu2ecLcLMCRelationship_TClassManip(TClass*);
   static void *new_mu2ecLcLMCRelationship(void *p = nullptr);
   static void *newArray_mu2ecLcLMCRelationship(Long_t size, void *p);
   static void delete_mu2ecLcLMCRelationship(void *p);
   static void deleteArray_mu2ecLcLMCRelationship(void *p);
   static void destruct_mu2ecLcLMCRelationship(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::MCRelationship*)
   {
      ::mu2e::MCRelationship *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::MCRelationship));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::MCRelationship", "MCRelationship.hh", 12,
                  typeid(::mu2e::MCRelationship), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLMCRelationship_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::MCRelationship) );
      instance.SetNew(&new_mu2ecLcLMCRelationship);
      instance.SetNewArray(&newArray_mu2ecLcLMCRelationship);
      instance.SetDelete(&delete_mu2ecLcLMCRelationship);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLMCRelationship);
      instance.SetDestructor(&destruct_mu2ecLcLMCRelationship);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::MCRelationship*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::MCRelationship*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::MCRelationship*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLMCRelationship_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::MCRelationship*>(nullptr))->GetClass();
      mu2ecLcLMCRelationship_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLMCRelationship_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLCrvHitInfoReco_Dictionary();
   static void mu2ecLcLCrvHitInfoReco_TClassManip(TClass*);
   static void *new_mu2ecLcLCrvHitInfoReco(void *p = nullptr);
   static void *newArray_mu2ecLcLCrvHitInfoReco(Long_t size, void *p);
   static void delete_mu2ecLcLCrvHitInfoReco(void *p);
   static void deleteArray_mu2ecLcLCrvHitInfoReco(void *p);
   static void destruct_mu2ecLcLCrvHitInfoReco(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::CrvHitInfoReco*)
   {
      ::mu2e::CrvHitInfoReco *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::CrvHitInfoReco));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::CrvHitInfoReco", "mu2e_namespace.hh", 228,
                  typeid(::mu2e::CrvHitInfoReco), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLCrvHitInfoReco_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::CrvHitInfoReco) );
      instance.SetNew(&new_mu2ecLcLCrvHitInfoReco);
      instance.SetNewArray(&newArray_mu2ecLcLCrvHitInfoReco);
      instance.SetDelete(&delete_mu2ecLcLCrvHitInfoReco);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLCrvHitInfoReco);
      instance.SetDestructor(&destruct_mu2ecLcLCrvHitInfoReco);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::CrvHitInfoReco*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::CrvHitInfoReco*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::CrvHitInfoReco*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLCrvHitInfoReco_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::CrvHitInfoReco*>(nullptr))->GetClass();
      mu2ecLcLCrvHitInfoReco_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLCrvHitInfoReco_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLHelixInfo_Dictionary();
   static void mu2ecLcLHelixInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLHelixInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLHelixInfo(Long_t size, void *p);
   static void delete_mu2ecLcLHelixInfo(void *p);
   static void deleteArray_mu2ecLcLHelixInfo(void *p);
   static void destruct_mu2ecLcLHelixInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::HelixInfo*)
   {
      ::mu2e::HelixInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::HelixInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::HelixInfo", "mu2e_namespace.hh", 507,
                  typeid(::mu2e::HelixInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLHelixInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::HelixInfo) );
      instance.SetNew(&new_mu2ecLcLHelixInfo);
      instance.SetNewArray(&newArray_mu2ecLcLHelixInfo);
      instance.SetDelete(&delete_mu2ecLcLHelixInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLHelixInfo);
      instance.SetDestructor(&destruct_mu2ecLcLHelixInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::HelixInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::HelixInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::HelixInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLHelixInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::HelixInfo*>(nullptr))->GetClass();
      mu2ecLcLHelixInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLHelixInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLLoopHelixInfo_Dictionary();
   static void mu2ecLcLLoopHelixInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLLoopHelixInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLLoopHelixInfo(Long_t size, void *p);
   static void delete_mu2ecLcLLoopHelixInfo(void *p);
   static void deleteArray_mu2ecLcLLoopHelixInfo(void *p);
   static void destruct_mu2ecLcLLoopHelixInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::LoopHelixInfo*)
   {
      ::mu2e::LoopHelixInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::LoopHelixInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::LoopHelixInfo", "mu2e_namespace.hh", 546,
                  typeid(::mu2e::LoopHelixInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLLoopHelixInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::LoopHelixInfo) );
      instance.SetNew(&new_mu2ecLcLLoopHelixInfo);
      instance.SetNewArray(&newArray_mu2ecLcLLoopHelixInfo);
      instance.SetDelete(&delete_mu2ecLcLLoopHelixInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLLoopHelixInfo);
      instance.SetDestructor(&destruct_mu2ecLcLLoopHelixInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::LoopHelixInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::LoopHelixInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::LoopHelixInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLLoopHelixInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::LoopHelixInfo*>(nullptr))->GetClass();
      mu2ecLcLLoopHelixInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLLoopHelixInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLSimInfo_Dictionary();
   static void mu2ecLcLSimInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLSimInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLSimInfo(Long_t size, void *p);
   static void delete_mu2ecLcLSimInfo(void *p);
   static void deleteArray_mu2ecLcLSimInfo(void *p);
   static void destruct_mu2ecLcLSimInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::SimInfo*)
   {
      ::mu2e::SimInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::SimInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::SimInfo", "mu2e_namespace.hh", 653,
                  typeid(::mu2e::SimInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLSimInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::SimInfo) );
      instance.SetNew(&new_mu2ecLcLSimInfo);
      instance.SetNewArray(&newArray_mu2ecLcLSimInfo);
      instance.SetDelete(&delete_mu2ecLcLSimInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLSimInfo);
      instance.SetDestructor(&destruct_mu2ecLcLSimInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::SimInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::SimInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::SimInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLSimInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::SimInfo*>(nullptr))->GetClass();
      mu2ecLcLSimInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLSimInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLSurfaceStepInfo_Dictionary();
   static void mu2ecLcLSurfaceStepInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLSurfaceStepInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLSurfaceStepInfo(Long_t size, void *p);
   static void delete_mu2ecLcLSurfaceStepInfo(void *p);
   static void deleteArray_mu2ecLcLSurfaceStepInfo(void *p);
   static void destruct_mu2ecLcLSurfaceStepInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::SurfaceStepInfo*)
   {
      ::mu2e::SurfaceStepInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::SurfaceStepInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::SurfaceStepInfo", "mu2e_namespace.hh", 674,
                  typeid(::mu2e::SurfaceStepInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLSurfaceStepInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::SurfaceStepInfo) );
      instance.SetNew(&new_mu2ecLcLSurfaceStepInfo);
      instance.SetNewArray(&newArray_mu2ecLcLSurfaceStepInfo);
      instance.SetDelete(&delete_mu2ecLcLSurfaceStepInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLSurfaceStepInfo);
      instance.SetDestructor(&destruct_mu2ecLcLSurfaceStepInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::SurfaceStepInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::SurfaceStepInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::SurfaceStepInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLSurfaceStepInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::SurfaceStepInfo*>(nullptr))->GetClass();
      mu2ecLcLSurfaceStepInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLSurfaceStepInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLTrkInfo_Dictionary();
   static void mu2ecLcLTrkInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLTrkInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLTrkInfo(Long_t size, void *p);
   static void delete_mu2ecLcLTrkInfo(void *p);
   static void deleteArray_mu2ecLcLTrkInfo(void *p);
   static void destruct_mu2ecLcLTrkInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::TrkInfo*)
   {
      ::mu2e::TrkInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::TrkInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::TrkInfo", "mu2e_namespace.hh", 724,
                  typeid(::mu2e::TrkInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLTrkInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::TrkInfo) );
      instance.SetNew(&new_mu2ecLcLTrkInfo);
      instance.SetNewArray(&newArray_mu2ecLcLTrkInfo);
      instance.SetDelete(&delete_mu2ecLcLTrkInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLTrkInfo);
      instance.SetDestructor(&destruct_mu2ecLcLTrkInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::TrkInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::TrkInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLTrkInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkInfo*>(nullptr))->GetClass();
      mu2ecLcLTrkInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLTrkInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLTrkInfoMC_Dictionary();
   static void mu2ecLcLTrkInfoMC_TClassManip(TClass*);
   static void *new_mu2ecLcLTrkInfoMC(void *p = nullptr);
   static void *newArray_mu2ecLcLTrkInfoMC(Long_t size, void *p);
   static void delete_mu2ecLcLTrkInfoMC(void *p);
   static void deleteArray_mu2ecLcLTrkInfoMC(void *p);
   static void destruct_mu2ecLcLTrkInfoMC(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::TrkInfoMC*)
   {
      ::mu2e::TrkInfoMC *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::TrkInfoMC));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::TrkInfoMC", "mu2e_namespace.hh", 767,
                  typeid(::mu2e::TrkInfoMC), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLTrkInfoMC_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::TrkInfoMC) );
      instance.SetNew(&new_mu2ecLcLTrkInfoMC);
      instance.SetNewArray(&newArray_mu2ecLcLTrkInfoMC);
      instance.SetDelete(&delete_mu2ecLcLTrkInfoMC);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLTrkInfoMC);
      instance.SetDestructor(&destruct_mu2ecLcLTrkInfoMC);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::TrkInfoMC*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::TrkInfoMC*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkInfoMC*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLTrkInfoMC_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkInfoMC*>(nullptr))->GetClass();
      mu2ecLcLTrkInfoMC_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLTrkInfoMC_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLTrkSegInfo_Dictionary();
   static void mu2ecLcLTrkSegInfo_TClassManip(TClass*);
   static void *new_mu2ecLcLTrkSegInfo(void *p = nullptr);
   static void *newArray_mu2ecLcLTrkSegInfo(Long_t size, void *p);
   static void delete_mu2ecLcLTrkSegInfo(void *p);
   static void deleteArray_mu2ecLcLTrkSegInfo(void *p);
   static void destruct_mu2ecLcLTrkSegInfo(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::TrkSegInfo*)
   {
      ::mu2e::TrkSegInfo *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::TrkSegInfo));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::TrkSegInfo", "mu2e_namespace.hh", 801,
                  typeid(::mu2e::TrkSegInfo), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLTrkSegInfo_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::TrkSegInfo) );
      instance.SetNew(&new_mu2ecLcLTrkSegInfo);
      instance.SetNewArray(&newArray_mu2ecLcLTrkSegInfo);
      instance.SetDelete(&delete_mu2ecLcLTrkSegInfo);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLTrkSegInfo);
      instance.SetDestructor(&destruct_mu2ecLcLTrkSegInfo);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::TrkSegInfo*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::TrkSegInfo*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkSegInfo*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLTrkSegInfo_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::TrkSegInfo*>(nullptr))->GetClass();
      mu2ecLcLTrkSegInfo_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLTrkSegInfo_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLCrvHitInfoMC_Dictionary();
   static void mu2ecLcLCrvHitInfoMC_TClassManip(TClass*);
   static void *new_mu2ecLcLCrvHitInfoMC(void *p = nullptr);
   static void *newArray_mu2ecLcLCrvHitInfoMC(Long_t size, void *p);
   static void delete_mu2ecLcLCrvHitInfoMC(void *p);
   static void deleteArray_mu2ecLcLCrvHitInfoMC(void *p);
   static void destruct_mu2ecLcLCrvHitInfoMC(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::CrvHitInfoMC*)
   {
      ::mu2e::CrvHitInfoMC *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::CrvHitInfoMC));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::CrvHitInfoMC", "mu2e_namespace.hh", 887,
                  typeid(::mu2e::CrvHitInfoMC), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLCrvHitInfoMC_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::CrvHitInfoMC) );
      instance.SetNew(&new_mu2ecLcLCrvHitInfoMC);
      instance.SetNewArray(&newArray_mu2ecLcLCrvHitInfoMC);
      instance.SetDelete(&delete_mu2ecLcLCrvHitInfoMC);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLCrvHitInfoMC);
      instance.SetDestructor(&destruct_mu2ecLcLCrvHitInfoMC);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::CrvHitInfoMC*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::CrvHitInfoMC*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::CrvHitInfoMC*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLCrvHitInfoMC_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::CrvHitInfoMC*>(nullptr))->GetClass();
      mu2ecLcLCrvHitInfoMC_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLCrvHitInfoMC_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   static TClass *mu2ecLcLTrackEvent_Dictionary();
   static void mu2ecLcLTrackEvent_TClassManip(TClass*);
   static void *new_mu2ecLcLTrackEvent(void *p = nullptr);
   static void *newArray_mu2ecLcLTrackEvent(Long_t size, void *p);
   static void delete_mu2ecLcLTrackEvent(void *p);
   static void deleteArray_mu2ecLcLTrackEvent(void *p);
   static void destruct_mu2ecLcLTrackEvent(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::mu2e::TrackEvent*)
   {
      ::mu2e::TrackEvent *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(::mu2e::TrackEvent));
      static ::ROOT::TGenericClassInfo 
         instance("mu2e::TrackEvent", "TrackEvent.hh", 8,
                  typeid(::mu2e::TrackEvent), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &mu2ecLcLTrackEvent_Dictionary, isa_proxy, 4,
                  sizeof(::mu2e::TrackEvent) );
      instance.SetNew(&new_mu2ecLcLTrackEvent);
      instance.SetNewArray(&newArray_mu2ecLcLTrackEvent);
      instance.SetDelete(&delete_mu2ecLcLTrackEvent);
      instance.SetDeleteArray(&deleteArray_mu2ecLcLTrackEvent);
      instance.SetDestructor(&destruct_mu2ecLcLTrackEvent);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::mu2e::TrackEvent*)
   {
      return GenerateInitInstanceLocal(static_cast<::mu2e::TrackEvent*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::mu2e::TrackEvent*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *mu2ecLcLTrackEvent_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const ::mu2e::TrackEvent*>(nullptr))->GetClass();
      mu2ecLcLTrackEvent_TClassManip(theClass);
   return theClass;
   }

   static void mu2ecLcLTrackEvent_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLMCRelationship(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::MCRelationship : new ::mu2e::MCRelationship;
   }
   static void *newArray_mu2ecLcLMCRelationship(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::MCRelationship[nElements] : new ::mu2e::MCRelationship[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLMCRelationship(void *p) {
      delete (static_cast<::mu2e::MCRelationship*>(p));
   }
   static void deleteArray_mu2ecLcLMCRelationship(void *p) {
      delete [] (static_cast<::mu2e::MCRelationship*>(p));
   }
   static void destruct_mu2ecLcLMCRelationship(void *p) {
      typedef ::mu2e::MCRelationship current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::MCRelationship

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLCrvHitInfoReco(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::CrvHitInfoReco : new ::mu2e::CrvHitInfoReco;
   }
   static void *newArray_mu2ecLcLCrvHitInfoReco(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::CrvHitInfoReco[nElements] : new ::mu2e::CrvHitInfoReco[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLCrvHitInfoReco(void *p) {
      delete (static_cast<::mu2e::CrvHitInfoReco*>(p));
   }
   static void deleteArray_mu2ecLcLCrvHitInfoReco(void *p) {
      delete [] (static_cast<::mu2e::CrvHitInfoReco*>(p));
   }
   static void destruct_mu2ecLcLCrvHitInfoReco(void *p) {
      typedef ::mu2e::CrvHitInfoReco current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::CrvHitInfoReco

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLHelixInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::HelixInfo : new ::mu2e::HelixInfo;
   }
   static void *newArray_mu2ecLcLHelixInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::HelixInfo[nElements] : new ::mu2e::HelixInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLHelixInfo(void *p) {
      delete (static_cast<::mu2e::HelixInfo*>(p));
   }
   static void deleteArray_mu2ecLcLHelixInfo(void *p) {
      delete [] (static_cast<::mu2e::HelixInfo*>(p));
   }
   static void destruct_mu2ecLcLHelixInfo(void *p) {
      typedef ::mu2e::HelixInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::HelixInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLLoopHelixInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::LoopHelixInfo : new ::mu2e::LoopHelixInfo;
   }
   static void *newArray_mu2ecLcLLoopHelixInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::LoopHelixInfo[nElements] : new ::mu2e::LoopHelixInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLLoopHelixInfo(void *p) {
      delete (static_cast<::mu2e::LoopHelixInfo*>(p));
   }
   static void deleteArray_mu2ecLcLLoopHelixInfo(void *p) {
      delete [] (static_cast<::mu2e::LoopHelixInfo*>(p));
   }
   static void destruct_mu2ecLcLLoopHelixInfo(void *p) {
      typedef ::mu2e::LoopHelixInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::LoopHelixInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLSimInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::SimInfo : new ::mu2e::SimInfo;
   }
   static void *newArray_mu2ecLcLSimInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::SimInfo[nElements] : new ::mu2e::SimInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLSimInfo(void *p) {
      delete (static_cast<::mu2e::SimInfo*>(p));
   }
   static void deleteArray_mu2ecLcLSimInfo(void *p) {
      delete [] (static_cast<::mu2e::SimInfo*>(p));
   }
   static void destruct_mu2ecLcLSimInfo(void *p) {
      typedef ::mu2e::SimInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::SimInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLSurfaceStepInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::SurfaceStepInfo : new ::mu2e::SurfaceStepInfo;
   }
   static void *newArray_mu2ecLcLSurfaceStepInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::SurfaceStepInfo[nElements] : new ::mu2e::SurfaceStepInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLSurfaceStepInfo(void *p) {
      delete (static_cast<::mu2e::SurfaceStepInfo*>(p));
   }
   static void deleteArray_mu2ecLcLSurfaceStepInfo(void *p) {
      delete [] (static_cast<::mu2e::SurfaceStepInfo*>(p));
   }
   static void destruct_mu2ecLcLSurfaceStepInfo(void *p) {
      typedef ::mu2e::SurfaceStepInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::SurfaceStepInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLTrkInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkInfo : new ::mu2e::TrkInfo;
   }
   static void *newArray_mu2ecLcLTrkInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkInfo[nElements] : new ::mu2e::TrkInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLTrkInfo(void *p) {
      delete (static_cast<::mu2e::TrkInfo*>(p));
   }
   static void deleteArray_mu2ecLcLTrkInfo(void *p) {
      delete [] (static_cast<::mu2e::TrkInfo*>(p));
   }
   static void destruct_mu2ecLcLTrkInfo(void *p) {
      typedef ::mu2e::TrkInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::TrkInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLTrkInfoMC(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkInfoMC : new ::mu2e::TrkInfoMC;
   }
   static void *newArray_mu2ecLcLTrkInfoMC(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkInfoMC[nElements] : new ::mu2e::TrkInfoMC[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLTrkInfoMC(void *p) {
      delete (static_cast<::mu2e::TrkInfoMC*>(p));
   }
   static void deleteArray_mu2ecLcLTrkInfoMC(void *p) {
      delete [] (static_cast<::mu2e::TrkInfoMC*>(p));
   }
   static void destruct_mu2ecLcLTrkInfoMC(void *p) {
      typedef ::mu2e::TrkInfoMC current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::TrkInfoMC

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLTrkSegInfo(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkSegInfo : new ::mu2e::TrkSegInfo;
   }
   static void *newArray_mu2ecLcLTrkSegInfo(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrkSegInfo[nElements] : new ::mu2e::TrkSegInfo[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLTrkSegInfo(void *p) {
      delete (static_cast<::mu2e::TrkSegInfo*>(p));
   }
   static void deleteArray_mu2ecLcLTrkSegInfo(void *p) {
      delete [] (static_cast<::mu2e::TrkSegInfo*>(p));
   }
   static void destruct_mu2ecLcLTrkSegInfo(void *p) {
      typedef ::mu2e::TrkSegInfo current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::TrkSegInfo

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLCrvHitInfoMC(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::CrvHitInfoMC : new ::mu2e::CrvHitInfoMC;
   }
   static void *newArray_mu2ecLcLCrvHitInfoMC(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::CrvHitInfoMC[nElements] : new ::mu2e::CrvHitInfoMC[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLCrvHitInfoMC(void *p) {
      delete (static_cast<::mu2e::CrvHitInfoMC*>(p));
   }
   static void deleteArray_mu2ecLcLCrvHitInfoMC(void *p) {
      delete [] (static_cast<::mu2e::CrvHitInfoMC*>(p));
   }
   static void destruct_mu2ecLcLCrvHitInfoMC(void *p) {
      typedef ::mu2e::CrvHitInfoMC current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::CrvHitInfoMC

namespace ROOT {
   // Wrappers around operator new
   static void *new_mu2ecLcLTrackEvent(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrackEvent : new ::mu2e::TrackEvent;
   }
   static void *newArray_mu2ecLcLTrackEvent(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) ::mu2e::TrackEvent[nElements] : new ::mu2e::TrackEvent[nElements];
   }
   // Wrapper around operator delete
   static void delete_mu2ecLcLTrackEvent(void *p) {
      delete (static_cast<::mu2e::TrackEvent*>(p));
   }
   static void deleteArray_mu2ecLcLTrackEvent(void *p) {
      delete [] (static_cast<::mu2e::TrackEvent*>(p));
   }
   static void destruct_mu2ecLcLTrackEvent(void *p) {
      typedef ::mu2e::TrackEvent current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::mu2e::TrackEvent

namespace ROOT {
   static TClass *vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_Dictionary();
   static void vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_TClassManip(TClass*);
   static void *new_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p = nullptr);
   static void *newArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(Long_t size, void *p);
   static void delete_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p);
   static void deleteArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p);
   static void destruct_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<vector<mu2e::TrkSegInfo> >*)
   {
      vector<vector<mu2e::TrkSegInfo> > *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<vector<mu2e::TrkSegInfo> >));
      static ::ROOT::TGenericClassInfo 
         instance("vector<vector<mu2e::TrkSegInfo> >", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<vector<mu2e::TrkSegInfo> >), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<vector<mu2e::TrkSegInfo> >) );
      instance.SetNew(&new_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR);
      instance.SetNewArray(&newArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR);
      instance.SetDelete(&delete_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR);
      instance.SetDeleteArray(&deleteArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR);
      instance.SetDestructor(&destruct_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<vector<mu2e::TrkSegInfo> > >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<vector<mu2e::TrkSegInfo> >","std::vector<std::vector<mu2e::TrkSegInfo, std::allocator<mu2e::TrkSegInfo> >, std::allocator<std::vector<mu2e::TrkSegInfo, std::allocator<mu2e::TrkSegInfo> > > >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::TrkSegInfo> >*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::TrkSegInfo> >*>(nullptr))->GetClass();
      vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::TrkSegInfo> > : new vector<vector<mu2e::TrkSegInfo> >;
   }
   static void *newArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::TrkSegInfo> >[nElements] : new vector<vector<mu2e::TrkSegInfo> >[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p) {
      delete (static_cast<vector<vector<mu2e::TrkSegInfo> >*>(p));
   }
   static void deleteArray_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p) {
      delete [] (static_cast<vector<vector<mu2e::TrkSegInfo> >*>(p));
   }
   static void destruct_vectorlEvectorlEmu2ecLcLTrkSegInfogRsPgR(void *p) {
      typedef vector<vector<mu2e::TrkSegInfo> > current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<vector<mu2e::TrkSegInfo> >

namespace ROOT {
   static TClass *vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_Dictionary();
   static void vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_TClassManip(TClass*);
   static void *new_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p = nullptr);
   static void *newArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(Long_t size, void *p);
   static void delete_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p);
   static void deleteArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p);
   static void destruct_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<vector<mu2e::SurfaceStepInfo> >*)
   {
      vector<vector<mu2e::SurfaceStepInfo> > *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<vector<mu2e::SurfaceStepInfo> >));
      static ::ROOT::TGenericClassInfo 
         instance("vector<vector<mu2e::SurfaceStepInfo> >", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<vector<mu2e::SurfaceStepInfo> >), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<vector<mu2e::SurfaceStepInfo> >) );
      instance.SetNew(&new_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR);
      instance.SetNewArray(&newArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR);
      instance.SetDelete(&delete_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR);
      instance.SetDeleteArray(&deleteArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR);
      instance.SetDestructor(&destruct_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<vector<mu2e::SurfaceStepInfo> > >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<vector<mu2e::SurfaceStepInfo> >","std::vector<std::vector<mu2e::SurfaceStepInfo, std::allocator<mu2e::SurfaceStepInfo> >, std::allocator<std::vector<mu2e::SurfaceStepInfo, std::allocator<mu2e::SurfaceStepInfo> > > >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::SurfaceStepInfo> >*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::SurfaceStepInfo> >*>(nullptr))->GetClass();
      vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::SurfaceStepInfo> > : new vector<vector<mu2e::SurfaceStepInfo> >;
   }
   static void *newArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::SurfaceStepInfo> >[nElements] : new vector<vector<mu2e::SurfaceStepInfo> >[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p) {
      delete (static_cast<vector<vector<mu2e::SurfaceStepInfo> >*>(p));
   }
   static void deleteArray_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p) {
      delete [] (static_cast<vector<vector<mu2e::SurfaceStepInfo> >*>(p));
   }
   static void destruct_vectorlEvectorlEmu2ecLcLSurfaceStepInfogRsPgR(void *p) {
      typedef vector<vector<mu2e::SurfaceStepInfo> > current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<vector<mu2e::SurfaceStepInfo> >

namespace ROOT {
   static TClass *vectorlEvectorlEmu2ecLcLSimInfogRsPgR_Dictionary();
   static void vectorlEvectorlEmu2ecLcLSimInfogRsPgR_TClassManip(TClass*);
   static void *new_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p = nullptr);
   static void *newArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(Long_t size, void *p);
   static void delete_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p);
   static void deleteArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p);
   static void destruct_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<vector<mu2e::SimInfo> >*)
   {
      vector<vector<mu2e::SimInfo> > *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<vector<mu2e::SimInfo> >));
      static ::ROOT::TGenericClassInfo 
         instance("vector<vector<mu2e::SimInfo> >", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<vector<mu2e::SimInfo> >), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEvectorlEmu2ecLcLSimInfogRsPgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<vector<mu2e::SimInfo> >) );
      instance.SetNew(&new_vectorlEvectorlEmu2ecLcLSimInfogRsPgR);
      instance.SetNewArray(&newArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR);
      instance.SetDelete(&delete_vectorlEvectorlEmu2ecLcLSimInfogRsPgR);
      instance.SetDeleteArray(&deleteArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR);
      instance.SetDestructor(&destruct_vectorlEvectorlEmu2ecLcLSimInfogRsPgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<vector<mu2e::SimInfo> > >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<vector<mu2e::SimInfo> >","std::vector<std::vector<mu2e::SimInfo, std::allocator<mu2e::SimInfo> >, std::allocator<std::vector<mu2e::SimInfo, std::allocator<mu2e::SimInfo> > > >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::SimInfo> >*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEvectorlEmu2ecLcLSimInfogRsPgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::SimInfo> >*>(nullptr))->GetClass();
      vectorlEvectorlEmu2ecLcLSimInfogRsPgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEvectorlEmu2ecLcLSimInfogRsPgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::SimInfo> > : new vector<vector<mu2e::SimInfo> >;
   }
   static void *newArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::SimInfo> >[nElements] : new vector<vector<mu2e::SimInfo> >[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p) {
      delete (static_cast<vector<vector<mu2e::SimInfo> >*>(p));
   }
   static void deleteArray_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p) {
      delete [] (static_cast<vector<vector<mu2e::SimInfo> >*>(p));
   }
   static void destruct_vectorlEvectorlEmu2ecLcLSimInfogRsPgR(void *p) {
      typedef vector<vector<mu2e::SimInfo> > current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<vector<mu2e::SimInfo> >

namespace ROOT {
   static TClass *vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_Dictionary();
   static void vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_TClassManip(TClass*);
   static void *new_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p = nullptr);
   static void *newArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(Long_t size, void *p);
   static void delete_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p);
   static void deleteArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p);
   static void destruct_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<vector<mu2e::LoopHelixInfo> >*)
   {
      vector<vector<mu2e::LoopHelixInfo> > *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<vector<mu2e::LoopHelixInfo> >));
      static ::ROOT::TGenericClassInfo 
         instance("vector<vector<mu2e::LoopHelixInfo> >", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<vector<mu2e::LoopHelixInfo> >), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<vector<mu2e::LoopHelixInfo> >) );
      instance.SetNew(&new_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR);
      instance.SetNewArray(&newArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR);
      instance.SetDelete(&delete_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR);
      instance.SetDeleteArray(&deleteArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR);
      instance.SetDestructor(&destruct_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<vector<mu2e::LoopHelixInfo> > >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<vector<mu2e::LoopHelixInfo> >","std::vector<std::vector<mu2e::LoopHelixInfo, std::allocator<mu2e::LoopHelixInfo> >, std::allocator<std::vector<mu2e::LoopHelixInfo, std::allocator<mu2e::LoopHelixInfo> > > >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::LoopHelixInfo> >*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::LoopHelixInfo> >*>(nullptr))->GetClass();
      vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::LoopHelixInfo> > : new vector<vector<mu2e::LoopHelixInfo> >;
   }
   static void *newArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::LoopHelixInfo> >[nElements] : new vector<vector<mu2e::LoopHelixInfo> >[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p) {
      delete (static_cast<vector<vector<mu2e::LoopHelixInfo> >*>(p));
   }
   static void deleteArray_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p) {
      delete [] (static_cast<vector<vector<mu2e::LoopHelixInfo> >*>(p));
   }
   static void destruct_vectorlEvectorlEmu2ecLcLLoopHelixInfogRsPgR(void *p) {
      typedef vector<vector<mu2e::LoopHelixInfo> > current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<vector<mu2e::LoopHelixInfo> >

namespace ROOT {
   static TClass *vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_Dictionary();
   static void vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_TClassManip(TClass*);
   static void *new_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p = nullptr);
   static void *newArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(Long_t size, void *p);
   static void delete_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p);
   static void deleteArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p);
   static void destruct_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<vector<mu2e::HelixInfo> >*)
   {
      vector<vector<mu2e::HelixInfo> > *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<vector<mu2e::HelixInfo> >));
      static ::ROOT::TGenericClassInfo 
         instance("vector<vector<mu2e::HelixInfo> >", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<vector<mu2e::HelixInfo> >), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<vector<mu2e::HelixInfo> >) );
      instance.SetNew(&new_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR);
      instance.SetNewArray(&newArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR);
      instance.SetDelete(&delete_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR);
      instance.SetDeleteArray(&deleteArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR);
      instance.SetDestructor(&destruct_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<vector<mu2e::HelixInfo> > >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<vector<mu2e::HelixInfo> >","std::vector<std::vector<mu2e::HelixInfo, std::allocator<mu2e::HelixInfo> >, std::allocator<std::vector<mu2e::HelixInfo, std::allocator<mu2e::HelixInfo> > > >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::HelixInfo> >*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<vector<mu2e::HelixInfo> >*>(nullptr))->GetClass();
      vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEvectorlEmu2ecLcLHelixInfogRsPgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::HelixInfo> > : new vector<vector<mu2e::HelixInfo> >;
   }
   static void *newArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<vector<mu2e::HelixInfo> >[nElements] : new vector<vector<mu2e::HelixInfo> >[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p) {
      delete (static_cast<vector<vector<mu2e::HelixInfo> >*>(p));
   }
   static void deleteArray_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p) {
      delete [] (static_cast<vector<vector<mu2e::HelixInfo> >*>(p));
   }
   static void destruct_vectorlEvectorlEmu2ecLcLHelixInfogRsPgR(void *p) {
      typedef vector<vector<mu2e::HelixInfo> > current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<vector<mu2e::HelixInfo> >

namespace ROOT {
   static TClass *vectorlEmu2ecLcLTrkSegInfogR_Dictionary();
   static void vectorlEmu2ecLcLTrkSegInfogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLTrkSegInfogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLTrkSegInfogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLTrkSegInfogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLTrkSegInfogR(void *p);
   static void destruct_vectorlEmu2ecLcLTrkSegInfogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::TrkSegInfo>*)
   {
      vector<mu2e::TrkSegInfo> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::TrkSegInfo>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::TrkSegInfo>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::TrkSegInfo>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLTrkSegInfogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::TrkSegInfo>) );
      instance.SetNew(&new_vectorlEmu2ecLcLTrkSegInfogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLTrkSegInfogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLTrkSegInfogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLTrkSegInfogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLTrkSegInfogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::TrkSegInfo> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::TrkSegInfo>","std::vector<mu2e::TrkSegInfo, std::allocator<mu2e::TrkSegInfo> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::TrkSegInfo>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLTrkSegInfogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::TrkSegInfo>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLTrkSegInfogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLTrkSegInfogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLTrkSegInfogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::TrkSegInfo> : new vector<mu2e::TrkSegInfo>;
   }
   static void *newArray_vectorlEmu2ecLcLTrkSegInfogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::TrkSegInfo>[nElements] : new vector<mu2e::TrkSegInfo>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLTrkSegInfogR(void *p) {
      delete (static_cast<vector<mu2e::TrkSegInfo>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLTrkSegInfogR(void *p) {
      delete [] (static_cast<vector<mu2e::TrkSegInfo>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLTrkSegInfogR(void *p) {
      typedef vector<mu2e::TrkSegInfo> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::TrkSegInfo>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLTrackEventgR_Dictionary();
   static void vectorlEmu2ecLcLTrackEventgR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLTrackEventgR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLTrackEventgR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLTrackEventgR(void *p);
   static void deleteArray_vectorlEmu2ecLcLTrackEventgR(void *p);
   static void destruct_vectorlEmu2ecLcLTrackEventgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::TrackEvent>*)
   {
      vector<mu2e::TrackEvent> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::TrackEvent>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::TrackEvent>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::TrackEvent>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLTrackEventgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::TrackEvent>) );
      instance.SetNew(&new_vectorlEmu2ecLcLTrackEventgR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLTrackEventgR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLTrackEventgR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLTrackEventgR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLTrackEventgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::TrackEvent> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::TrackEvent>","std::vector<mu2e::TrackEvent, std::allocator<mu2e::TrackEvent> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::TrackEvent>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLTrackEventgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::TrackEvent>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLTrackEventgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLTrackEventgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLTrackEventgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::TrackEvent> : new vector<mu2e::TrackEvent>;
   }
   static void *newArray_vectorlEmu2ecLcLTrackEventgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::TrackEvent>[nElements] : new vector<mu2e::TrackEvent>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLTrackEventgR(void *p) {
      delete (static_cast<vector<mu2e::TrackEvent>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLTrackEventgR(void *p) {
      delete [] (static_cast<vector<mu2e::TrackEvent>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLTrackEventgR(void *p) {
      typedef vector<mu2e::TrackEvent> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::TrackEvent>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLSurfaceStepInfogR_Dictionary();
   static void vectorlEmu2ecLcLSurfaceStepInfogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLSurfaceStepInfogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLSurfaceStepInfogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLSurfaceStepInfogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLSurfaceStepInfogR(void *p);
   static void destruct_vectorlEmu2ecLcLSurfaceStepInfogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::SurfaceStepInfo>*)
   {
      vector<mu2e::SurfaceStepInfo> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::SurfaceStepInfo>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::SurfaceStepInfo>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::SurfaceStepInfo>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLSurfaceStepInfogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::SurfaceStepInfo>) );
      instance.SetNew(&new_vectorlEmu2ecLcLSurfaceStepInfogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLSurfaceStepInfogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLSurfaceStepInfogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLSurfaceStepInfogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLSurfaceStepInfogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::SurfaceStepInfo> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::SurfaceStepInfo>","std::vector<mu2e::SurfaceStepInfo, std::allocator<mu2e::SurfaceStepInfo> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::SurfaceStepInfo>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLSurfaceStepInfogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::SurfaceStepInfo>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLSurfaceStepInfogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLSurfaceStepInfogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLSurfaceStepInfogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::SurfaceStepInfo> : new vector<mu2e::SurfaceStepInfo>;
   }
   static void *newArray_vectorlEmu2ecLcLSurfaceStepInfogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::SurfaceStepInfo>[nElements] : new vector<mu2e::SurfaceStepInfo>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLSurfaceStepInfogR(void *p) {
      delete (static_cast<vector<mu2e::SurfaceStepInfo>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLSurfaceStepInfogR(void *p) {
      delete [] (static_cast<vector<mu2e::SurfaceStepInfo>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLSurfaceStepInfogR(void *p) {
      typedef vector<mu2e::SurfaceStepInfo> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::SurfaceStepInfo>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLSimInfogR_Dictionary();
   static void vectorlEmu2ecLcLSimInfogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLSimInfogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLSimInfogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLSimInfogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLSimInfogR(void *p);
   static void destruct_vectorlEmu2ecLcLSimInfogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::SimInfo>*)
   {
      vector<mu2e::SimInfo> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::SimInfo>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::SimInfo>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::SimInfo>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLSimInfogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::SimInfo>) );
      instance.SetNew(&new_vectorlEmu2ecLcLSimInfogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLSimInfogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLSimInfogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLSimInfogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLSimInfogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::SimInfo> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::SimInfo>","std::vector<mu2e::SimInfo, std::allocator<mu2e::SimInfo> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::SimInfo>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLSimInfogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::SimInfo>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLSimInfogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLSimInfogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLSimInfogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::SimInfo> : new vector<mu2e::SimInfo>;
   }
   static void *newArray_vectorlEmu2ecLcLSimInfogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::SimInfo>[nElements] : new vector<mu2e::SimInfo>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLSimInfogR(void *p) {
      delete (static_cast<vector<mu2e::SimInfo>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLSimInfogR(void *p) {
      delete [] (static_cast<vector<mu2e::SimInfo>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLSimInfogR(void *p) {
      typedef vector<mu2e::SimInfo> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::SimInfo>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLLoopHelixInfogR_Dictionary();
   static void vectorlEmu2ecLcLLoopHelixInfogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLLoopHelixInfogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLLoopHelixInfogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLLoopHelixInfogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLLoopHelixInfogR(void *p);
   static void destruct_vectorlEmu2ecLcLLoopHelixInfogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::LoopHelixInfo>*)
   {
      vector<mu2e::LoopHelixInfo> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::LoopHelixInfo>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::LoopHelixInfo>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::LoopHelixInfo>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLLoopHelixInfogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::LoopHelixInfo>) );
      instance.SetNew(&new_vectorlEmu2ecLcLLoopHelixInfogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLLoopHelixInfogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLLoopHelixInfogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLLoopHelixInfogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLLoopHelixInfogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::LoopHelixInfo> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::LoopHelixInfo>","std::vector<mu2e::LoopHelixInfo, std::allocator<mu2e::LoopHelixInfo> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::LoopHelixInfo>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLLoopHelixInfogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::LoopHelixInfo>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLLoopHelixInfogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLLoopHelixInfogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLLoopHelixInfogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::LoopHelixInfo> : new vector<mu2e::LoopHelixInfo>;
   }
   static void *newArray_vectorlEmu2ecLcLLoopHelixInfogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::LoopHelixInfo>[nElements] : new vector<mu2e::LoopHelixInfo>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLLoopHelixInfogR(void *p) {
      delete (static_cast<vector<mu2e::LoopHelixInfo>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLLoopHelixInfogR(void *p) {
      delete [] (static_cast<vector<mu2e::LoopHelixInfo>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLLoopHelixInfogR(void *p) {
      typedef vector<mu2e::LoopHelixInfo> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::LoopHelixInfo>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLHelixInfogR_Dictionary();
   static void vectorlEmu2ecLcLHelixInfogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLHelixInfogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLHelixInfogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLHelixInfogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLHelixInfogR(void *p);
   static void destruct_vectorlEmu2ecLcLHelixInfogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::HelixInfo>*)
   {
      vector<mu2e::HelixInfo> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::HelixInfo>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::HelixInfo>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::HelixInfo>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLHelixInfogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::HelixInfo>) );
      instance.SetNew(&new_vectorlEmu2ecLcLHelixInfogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLHelixInfogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLHelixInfogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLHelixInfogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLHelixInfogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::HelixInfo> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::HelixInfo>","std::vector<mu2e::HelixInfo, std::allocator<mu2e::HelixInfo> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::HelixInfo>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLHelixInfogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::HelixInfo>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLHelixInfogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLHelixInfogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLHelixInfogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::HelixInfo> : new vector<mu2e::HelixInfo>;
   }
   static void *newArray_vectorlEmu2ecLcLHelixInfogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::HelixInfo>[nElements] : new vector<mu2e::HelixInfo>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLHelixInfogR(void *p) {
      delete (static_cast<vector<mu2e::HelixInfo>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLHelixInfogR(void *p) {
      delete [] (static_cast<vector<mu2e::HelixInfo>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLHelixInfogR(void *p) {
      typedef vector<mu2e::HelixInfo> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::HelixInfo>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLCrvHitInfoRecogR_Dictionary();
   static void vectorlEmu2ecLcLCrvHitInfoRecogR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLCrvHitInfoRecogR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p);
   static void deleteArray_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p);
   static void destruct_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::CrvHitInfoReco>*)
   {
      vector<mu2e::CrvHitInfoReco> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::CrvHitInfoReco>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::CrvHitInfoReco>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::CrvHitInfoReco>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLCrvHitInfoRecogR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::CrvHitInfoReco>) );
      instance.SetNew(&new_vectorlEmu2ecLcLCrvHitInfoRecogR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLCrvHitInfoRecogR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLCrvHitInfoRecogR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLCrvHitInfoRecogR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLCrvHitInfoRecogR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::CrvHitInfoReco> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::CrvHitInfoReco>","std::vector<mu2e::CrvHitInfoReco, std::allocator<mu2e::CrvHitInfoReco> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::CrvHitInfoReco>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLCrvHitInfoRecogR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::CrvHitInfoReco>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLCrvHitInfoRecogR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLCrvHitInfoRecogR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::CrvHitInfoReco> : new vector<mu2e::CrvHitInfoReco>;
   }
   static void *newArray_vectorlEmu2ecLcLCrvHitInfoRecogR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::CrvHitInfoReco>[nElements] : new vector<mu2e::CrvHitInfoReco>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p) {
      delete (static_cast<vector<mu2e::CrvHitInfoReco>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p) {
      delete [] (static_cast<vector<mu2e::CrvHitInfoReco>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLCrvHitInfoRecogR(void *p) {
      typedef vector<mu2e::CrvHitInfoReco> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::CrvHitInfoReco>

namespace ROOT {
   static TClass *vectorlEmu2ecLcLCrvHitInfoMCgR_Dictionary();
   static void vectorlEmu2ecLcLCrvHitInfoMCgR_TClassManip(TClass*);
   static void *new_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p = nullptr);
   static void *newArray_vectorlEmu2ecLcLCrvHitInfoMCgR(Long_t size, void *p);
   static void delete_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p);
   static void deleteArray_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p);
   static void destruct_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<mu2e::CrvHitInfoMC>*)
   {
      vector<mu2e::CrvHitInfoMC> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<mu2e::CrvHitInfoMC>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<mu2e::CrvHitInfoMC>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<mu2e::CrvHitInfoMC>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEmu2ecLcLCrvHitInfoMCgR_Dictionary, isa_proxy, 4,
                  sizeof(vector<mu2e::CrvHitInfoMC>) );
      instance.SetNew(&new_vectorlEmu2ecLcLCrvHitInfoMCgR);
      instance.SetNewArray(&newArray_vectorlEmu2ecLcLCrvHitInfoMCgR);
      instance.SetDelete(&delete_vectorlEmu2ecLcLCrvHitInfoMCgR);
      instance.SetDeleteArray(&deleteArray_vectorlEmu2ecLcLCrvHitInfoMCgR);
      instance.SetDestructor(&destruct_vectorlEmu2ecLcLCrvHitInfoMCgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<mu2e::CrvHitInfoMC> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<mu2e::CrvHitInfoMC>","std::vector<mu2e::CrvHitInfoMC, std::allocator<mu2e::CrvHitInfoMC> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<mu2e::CrvHitInfoMC>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEmu2ecLcLCrvHitInfoMCgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<mu2e::CrvHitInfoMC>*>(nullptr))->GetClass();
      vectorlEmu2ecLcLCrvHitInfoMCgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEmu2ecLcLCrvHitInfoMCgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::CrvHitInfoMC> : new vector<mu2e::CrvHitInfoMC>;
   }
   static void *newArray_vectorlEmu2ecLcLCrvHitInfoMCgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<mu2e::CrvHitInfoMC>[nElements] : new vector<mu2e::CrvHitInfoMC>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p) {
      delete (static_cast<vector<mu2e::CrvHitInfoMC>*>(p));
   }
   static void deleteArray_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p) {
      delete [] (static_cast<vector<mu2e::CrvHitInfoMC>*>(p));
   }
   static void destruct_vectorlEmu2ecLcLCrvHitInfoMCgR(void *p) {
      typedef vector<mu2e::CrvHitInfoMC> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<mu2e::CrvHitInfoMC>

namespace ROOT {
   static TClass *vectorlEintgR_Dictionary();
   static void vectorlEintgR_TClassManip(TClass*);
   static void *new_vectorlEintgR(void *p = nullptr);
   static void *newArray_vectorlEintgR(Long_t size, void *p);
   static void delete_vectorlEintgR(void *p);
   static void deleteArray_vectorlEintgR(void *p);
   static void destruct_vectorlEintgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<int>*)
   {
      vector<int> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<int>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<int>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<int>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEintgR_Dictionary, isa_proxy, 0,
                  sizeof(vector<int>) );
      instance.SetNew(&new_vectorlEintgR);
      instance.SetNewArray(&newArray_vectorlEintgR);
      instance.SetDelete(&delete_vectorlEintgR);
      instance.SetDeleteArray(&deleteArray_vectorlEintgR);
      instance.SetDestructor(&destruct_vectorlEintgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<int> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<int>","std::vector<int, std::allocator<int> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<int>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEintgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<int>*>(nullptr))->GetClass();
      vectorlEintgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEintgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEintgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<int> : new vector<int>;
   }
   static void *newArray_vectorlEintgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<int>[nElements] : new vector<int>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEintgR(void *p) {
      delete (static_cast<vector<int>*>(p));
   }
   static void deleteArray_vectorlEintgR(void *p) {
      delete [] (static_cast<vector<int>*>(p));
   }
   static void destruct_vectorlEintgR(void *p) {
      typedef vector<int> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<int>

namespace ROOT {
   static TClass *vectorlEfloatgR_Dictionary();
   static void vectorlEfloatgR_TClassManip(TClass*);
   static void *new_vectorlEfloatgR(void *p = nullptr);
   static void *newArray_vectorlEfloatgR(Long_t size, void *p);
   static void delete_vectorlEfloatgR(void *p);
   static void deleteArray_vectorlEfloatgR(void *p);
   static void destruct_vectorlEfloatgR(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const vector<float>*)
   {
      vector<float> *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TIsAProxy(typeid(vector<float>));
      static ::ROOT::TGenericClassInfo 
         instance("vector<float>", -2, "c++/13.3.0/vector", 428,
                  typeid(vector<float>), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &vectorlEfloatgR_Dictionary, isa_proxy, 0,
                  sizeof(vector<float>) );
      instance.SetNew(&new_vectorlEfloatgR);
      instance.SetNewArray(&newArray_vectorlEfloatgR);
      instance.SetDelete(&delete_vectorlEfloatgR);
      instance.SetDeleteArray(&deleteArray_vectorlEfloatgR);
      instance.SetDestructor(&destruct_vectorlEfloatgR);
      instance.AdoptCollectionProxyInfo(TCollectionProxyInfo::Generate(TCollectionProxyInfo::Pushback< vector<float> >()));

      instance.AdoptAlternate(::ROOT::AddClassAlternate("vector<float>","std::vector<float, std::allocator<float> >"));
      return &instance;
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const vector<float>*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));

   // Dictionary for non-ClassDef classes
   static TClass *vectorlEfloatgR_Dictionary() {
      TClass* theClass =::ROOT::GenerateInitInstanceLocal(static_cast<const vector<float>*>(nullptr))->GetClass();
      vectorlEfloatgR_TClassManip(theClass);
   return theClass;
   }

   static void vectorlEfloatgR_TClassManip(TClass* ){
   }

} // end of namespace ROOT

namespace ROOT {
   // Wrappers around operator new
   static void *new_vectorlEfloatgR(void *p) {
      return  p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<float> : new vector<float>;
   }
   static void *newArray_vectorlEfloatgR(Long_t nElements, void *p) {
      return p ? ::new(static_cast<::ROOT::Internal::TOperatorNewHelper*>(p)) vector<float>[nElements] : new vector<float>[nElements];
   }
   // Wrapper around operator delete
   static void delete_vectorlEfloatgR(void *p) {
      delete (static_cast<vector<float>*>(p));
   }
   static void deleteArray_vectorlEfloatgR(void *p) {
      delete [] (static_cast<vector<float>*>(p));
   }
   static void destruct_vectorlEfloatgR(void *p) {
      typedef vector<float> current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class vector<float>

namespace {
  void TriggerDictionaryInitialization_libcosmicRateDict_Impl() {
    static const char* headers[] = {
"TrackEvent.hh",
nullptr
    };
    static const char* includePaths[] = {
"/exp/mu2e/app/users/nmharris/se/singleElectron/src",
"////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////cvmfs/mu2e.opensciencegrid.org/spackages/241207/spack/opt/spack/linux-almalinux9-x86_64_v2/gcc-13.3.0/root-6.32.06-oxcmy6p7yuy2lptemnwcizm3fov6fugi/include/root",
"/exp/mu2e/app/users/nmharris/se/singleElectron/run_dir/",
nullptr
    };
    static const char* fwdDeclCode = R"DICTFWDDCLS(
#line 1 "libcosmicRateDict dictionary forward declarations' payload"
#pragma clang diagnostic ignored "-Wkeyword-compat"
#pragma clang diagnostic ignored "-Wignored-attributes"
#pragma clang diagnostic ignored "-Wreturn-type-c-linkage"
extern int __Cling_AutoLoading_Map;
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  CrvHitInfoReco;}
namespace std{template <typename _Tp> class __attribute__((annotate("$clingAutoload$bits/allocator.h")))  __attribute__((annotate("$clingAutoload$string")))  allocator;
}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  CrvHitInfoMC;}
namespace mu2e{class __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  TrackEvent;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  SimInfo;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  HelixInfo;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  LoopHelixInfo;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  TrkSegInfo;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  SurfaceStepInfo;}
namespace mu2e{class __attribute__((annotate("$clingAutoload$MCRelationship.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  MCRelationship;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  TrkInfo;}
namespace mu2e{struct __attribute__((annotate("$clingAutoload$mu2e_namespace.hh")))  __attribute__((annotate("$clingAutoload$TrackEvent.hh")))  TrkInfoMC;}
)DICTFWDDCLS";
    static const char* payloadCode = R"DICTPAYLOAD(
#line 1 "libcosmicRateDict dictionary payload"


#define _BACKWARD_BACKWARD_WARNING_H
// Inline headers
#include "TrackEvent.hh"

#undef  _BACKWARD_BACKWARD_WARNING_H
)DICTPAYLOAD";
    static const char* classesHeaders[] = {
"mu2e::CrvHitInfoMC", payloadCode, "@",
"mu2e::CrvHitInfoReco", payloadCode, "@",
"mu2e::HelixInfo", payloadCode, "@",
"mu2e::LoopHelixInfo", payloadCode, "@",
"mu2e::MCRelationship", payloadCode, "@",
"mu2e::SimInfo", payloadCode, "@",
"mu2e::SurfaceStepInfo", payloadCode, "@",
"mu2e::TrackEvent", payloadCode, "@",
"mu2e::TrkInfo", payloadCode, "@",
"mu2e::TrkInfoMC", payloadCode, "@",
"mu2e::TrkSegInfo", payloadCode, "@",
nullptr
};
    static bool isInitialized = false;
    if (!isInitialized) {
      TROOT::RegisterModule("libcosmicRateDict",
        headers, includePaths, payloadCode, fwdDeclCode,
        TriggerDictionaryInitialization_libcosmicRateDict_Impl, {}, classesHeaders, /*hasCxxModule*/false);
      isInitialized = true;
    }
  }
  static struct DictInit {
    DictInit() {
      TriggerDictionaryInitialization_libcosmicRateDict_Impl();
    }
  } __TheDictionaryInitializer;
}
void TriggerDictionaryInitialization_libcosmicRateDict() {
  TriggerDictionaryInitialization_libcosmicRateDict_Impl();
}
