/* ********************************************************************** **
**  Ladruno recorder — Domain-native Contract 2 minor-4 AEM & ACTIVE IO.  **
**  Ladruno_AEMResults.h                                                  **
**                                                                        **
**  Writes:                                                               **
**    - MODEL/AEM_BLOCKS, MODEL/AEM_INTERFACES, optional MODEL/AEM_REBARS **
**    - RESULTS/ON_AEM_BLOCKS (incl. shuffle+deflate ACTIVE),             **
**      RESULTS/ON_AEM_INTERFACES (DAMAGE, SEPARATED, CRACK_WIDTH, FORCE, **
**      STATE_CODE), optional RESULTS/ON_AEM_REBARS                       **
**    - RESULTS/ON_ELEMENTS/ACTIVE (shuffle+deflate FE element mask)      **
**                                                                        **
**  Follows the LadrunoRecorder WP-233 SWMR layout-step lifecycle:        **
**  groups/datasets are created while info.layout_open == true, step rows **
**  evaluated on a layout step are held in memory until closeLayout()     **
**  arms SWMR and calls reacquireHandles() + commitPending().             **
** ********************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

#ifndef Ladruno_AEMResults_h
#define Ladruno_AEMResults_h

#include "Ladruno_Types.h"

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

class Domain;
class Element;
class Node;
class LadrunoAEMInterface2D;
class LadrunoAEMInterface3D;

namespace ladruno {

	// -------------------------------------------------------------------------
	// FE Element Active Mask Writer (RESULTS/ON_ELEMENTS/ACTIVE, minor >= 4)
	// -------------------------------------------------------------------------
	class ElementActiveWriter {
	public:
		ElementActiveWriter();
		~ElementActiveWriter();

		bool active() const { return m_active; }
		int beginStage(detail::ProcessInfo& info,
		               const std::vector<Element*>& feElems,
		               bool enabled);
		int recordStep(detail::ProcessInfo& info);
		void releaseHandles();
		bool reacquireHandles(detail::ProcessInfo& info);
		void commitPending(detail::ProcessInfo& info);
		void clear();

	private:
		int writeRow(int step, double time, const std::vector<uint8_t>& row);

		bool m_active;
		std::string m_groupPath;
		std::vector<Element*> m_elems;
		hsize_t m_t;
		hid_t m_dsData;
		hid_t m_dsStep;
		hid_t m_dsTime;

		bool m_hasPending;
		int m_pendStep;
		double m_pendTime;
		std::vector<uint8_t> m_pendRow;
	};

	// -------------------------------------------------------------------------
	// Domain-Native AEM Stage Writer (Contract 2 minor 4)
	// -------------------------------------------------------------------------
	class AEMStageWriter {
	public:
		AEMStageWriter();
		~AEMStageWriter();

		static bool domainHasAEM(Domain* dom,
		                         bool hasRegion,
		                         const std::vector<int>& elemSet);

		bool hasAEM() const { return m_hasAEM; }
		int beginStage(detail::ProcessInfo& info,
		               bool hasRegion,
		               const std::vector<int>& elemSet,
		               const std::vector<Node*>& modelNodes,
		               const std::string& aemModelPath);
		int recordStep(detail::ProcessInfo& info);
		void releaseHandles();
		bool reacquireHandles(detail::ProcessInfo& info);
		void commitPending(detail::ProcessInfo& info);
		void clear();

	private:
		struct PendingStep {
			int step = 0;
			double time = 0.0;
			std::vector<double> blkDisp;
			std::vector<double> blkVel;
			std::vector<uint8_t> blkActive;
			int32_t activeContacts = 0;
			std::vector<double> ifcDamage;
			std::vector<uint8_t> ifcSep;
			std::vector<double> ifcCrackW;
			std::vector<double> ifcForce;
			std::vector<uint8_t> ifcState;
			std::vector<double> rebStrain;
			std::vector<double> rebStress;
			std::vector<uint8_t> rebState;
		};

		int writeStep(const PendingStep& ps);

		bool m_hasAEM;
		int m_ndim;
		std::string m_stagePrefix;
		hsize_t m_t;

		// Stage entities (ordered by strictly increasing Domain tag)
		std::vector<Node*> m_blockNodes;
		std::vector<int32_t> m_blockTags;
		std::vector<LadrunoAEMInterface2D*> m_ifaces2D;
		std::vector<LadrunoAEMInterface3D*> m_ifaces3D;
		// Per-block incident interfaces in ascending interface-tag order (for ACTIVE & 3D Y1)
		std::vector<std::vector<LadrunoAEMInterface2D*> > m_blkInc2D;
		std::vector<std::vector<std::pair<LadrunoAEMInterface3D*, int> > > m_blkInc3D;
		// Last committed 3D rotation vector per block (fallback if all incident interfaces deactivated)
		std::vector<double> m_lastRot3D;
		bool m_rotMismatchWarned;
		size_t m_nRebars;

		// Open HDF5 dataset handles (released before SWMR / closeLayout)
		hid_t m_rbStep, m_rbTime, m_rbDisp, m_rbVel, m_rbActiveContacts, m_rbActive;
		hid_t m_riStep, m_riTime, m_riDamage, m_riSep, m_riCrackW, m_riForce, m_riState;
		hid_t m_rrStep, m_rrTime, m_rrStrain, m_rrStress, m_rrState;

		bool m_hasPending;
		PendingStep m_pending;
	};

}  // namespace ladruno

#endif  // Ladruno_AEMResults_h
