/* ********************************************************************** **
**  Ladruno recorder — Domain-native Contract 2 minor-4 AEM & ACTIVE IO.  **
**  Ladruno_AEMResults.cpp                                                **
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

#include "Ladruno_AEMResults.h"
#include "Ladruno_Hdf5.h"

#include "LadrunoAEMIO.h"
#include "LadrunoAEMInterface2D.h"
#include "LadrunoAEMInterface3D.h"

#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>
#include <Matrix.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <Vector.h>
#include <classTags.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>

namespace ladruno {

namespace {

void closeDS(hid_t& h)
{
	if (h >= 0) {
		H5Dclose(h);
		h = HID_INVALID;
	}
}

bool writeStaticDS(hid_t loc,
                   const char* name,
                   hid_t fileType,
                   hid_t memType,
                   int rank,
                   const hsize_t* dims,
                   const void* data,
                   int compress)
{
	hsize_t total = 1;
	for (int i = 0; i < rank; ++i) total *= dims[i];
	hid_t sp = H5Screate_simple(rank, dims, NULL);
	hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
	if (compress > 0 && total > 0) {
		hsize_t cdims[4];
		for (int i = 0; i < rank; ++i) cdims[i] = std::max<hsize_t>(1, dims[i]);
		H5Pset_chunk(dcpl, rank, cdims);
		H5Pset_shuffle(dcpl);
		H5Pset_deflate(dcpl, static_cast<unsigned>(std::min(compress, 9)));
	}
	hid_t ds = H5Dcreate2(loc, name, fileType, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
	H5Pclose(dcpl);
	H5Sclose(sp);
	if (ds < 0) return false;
	bool ok = true;
	if (total > 0) {
		ok = (H5Dwrite(ds, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) >= 0);
	}
	H5Dclose(ds);
	return ok;
}

hid_t createExtensibleDS(hid_t loc,
                         const char* name,
                         hid_t fileType,
                         int rank,
                         const hsize_t* fixedTail,
                         hsize_t chunkT,
                         int compress,
                         bool forceShuffleDeflate = false)
{
	hsize_t dims[4] = {0, 0, 0, 0};
	hsize_t maxDims[4] = {H5S_UNLIMITED, 0, 0, 0};
	hsize_t chunkDims[4] = {std::max<hsize_t>(1, chunkT), 0, 0, 0};
	for (int i = 1; i < rank; ++i) {
		dims[i] = fixedTail[i - 1];
		maxDims[i] = fixedTail[i - 1];
		chunkDims[i] = std::max<hsize_t>(1, fixedTail[i - 1]);
	}
	hid_t sp = H5Screate_simple(rank, dims, maxDims);
	hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
	H5Pset_chunk(dcpl, rank, chunkDims);
	const int lvl = forceShuffleDeflate ? std::max(1, std::min(compress, 9)) : std::min(compress, 9);
	if (lvl > 0) {
		H5Pset_shuffle(dcpl);
		H5Pset_deflate(dcpl, static_cast<unsigned>(lvl));
	}
	hid_t ds = H5Dcreate2(loc, name, fileType, sp, H5P_DEFAULT, dcpl, H5P_DEFAULT);
	H5Pclose(dcpl);
	H5Sclose(sp);
	return ds;
}

int appendSlab(hid_t ds,
               hid_t memType,
               int rank,
               const hsize_t* fixedTail,
               hsize_t curT,
               const void* data)
{
	if (ds < 0) return -1;
	hsize_t newDims[4] = {curT + 1, 0, 0, 0};
	hsize_t start[4] = {curT, 0, 0, 0};
	hsize_t count[4] = {1, 0, 0, 0};
	for (int i = 1; i < rank; ++i) {
		newDims[i] = fixedTail[i - 1];
		count[i] = fixedTail[i - 1];
	}
	if (H5Dset_extent(ds, newDims) < 0) return -1;
	for (int i = 1; i < rank; ++i) {
		if (fixedTail[i - 1] == 0) return 0;
	}
	hid_t fsp = H5Dget_space(ds);
	if (fsp < 0) return -1;
	if (H5Sselect_hyperslab(fsp, H5S_SELECT_SET, start, NULL, count, NULL) < 0) {
		H5Sclose(fsp);
		return -1;
	}
	hid_t msp = H5Screate_simple(rank, count, NULL);
	herr_t st = H5Dwrite(ds, memType, msp, fsp, H5P_DEFAULT, data);
	H5Sclose(msp);
	H5Sclose(fsp);
	return (st >= 0) ? 0 : -1;
}

struct Pt2 {
	double x;
	double y;
};

double cross2(const Pt2& o, const Pt2& a, const Pt2& b)
{
	return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

double polyArea2(const std::vector<Pt2>& pts)
{
	if (pts.size() < 3) return 0.0;
	double a = 0.0;
	for (size_t i = 0; i < pts.size(); ++i) {
		const Pt2& p = pts[i];
		const Pt2& q = pts[(i + 1) % pts.size()];
		a += p.x * q.y - q.x * p.y;
	}
	return 0.5 * a;
}

// Synthesize a CCW convex 2D local polygon (>= 3 vertices) from incident
// interface face segments relative to the block centroid c0.
void synthesizeBlockPoly2D(const double c0[2],
                           const std::vector<LadrunoAEMInterface2D*>& inc,
                           std::vector<double>& outLocalXY)
{
	outLocalXY.clear();
	std::vector<Pt2> pts;
	for (size_t i = 0; i < inc.size(); ++i) {
		const double* p0 = inc[i]->p0();
		const double* p1 = inc[i]->p1();
		pts.push_back({p0[0] - c0[0], p0[1] - c0[1]});
		pts.push_back({p1[0] - c0[0], p1[1] - c0[1]});
	}

	// Sort and deduplicate within 1e-9
	std::sort(pts.begin(), pts.end(), [](const Pt2& a, const Pt2& b) {
		if (std::fabs(a.x - b.x) > 1.0e-9) return a.x < b.x;
		return a.y < b.y;
	});
	std::vector<Pt2> uniq;
	for (size_t i = 0; i < pts.size(); ++i) {
		bool dup = false;
		for (size_t j = 0; j < uniq.size(); ++j) {
			if (std::hypot(pts[i].x - uniq[j].x, pts[i].y - uniq[j].y) <= 1.0e-9) {
				dup = true;
				break;
			}
		}
		if (!dup) uniq.push_back(pts[i]);
	}

	// Andrew's monotone chain convex hull
	if (uniq.size() >= 3) {
		std::vector<Pt2> h(2 * uniq.size());
		size_t k = 0;
		for (size_t i = 0; i < uniq.size(); ++i) {
			while (k >= 2 && cross2(h[k - 2], h[k - 1], uniq[i]) <= 1.0e-12) --k;
			h[k++] = uniq[i];
		}
		for (size_t i = uniq.size() - 1, t = k + 1; i > 0; --i) {
			while (k >= t && cross2(h[k - 2], h[k - 1], uniq[i - 1]) <= 1.0e-12) --k;
			h[k++] = uniq[i - 1];
		}
		if (k > 1) h.resize(k - 1);
		if (h.size() >= 3 && polyArea2(h) > 1.0e-12) {
			outLocalXY.reserve(h.size() * 2);
			for (size_t i = 0; i < h.size(); ++i) {
				outLocalXY.push_back(h[i].x);
				outLocalXY.push_back(h[i].y);
			}
			return;
		}
	}

	// Fallback for 1 interface segment (or collinear vertices): symmetric CCW
	// rectangle centered on c0 matching the first incident segment [p0, p1].
	double mx = 0.5, my = 0.0, sx = 0.0, sy = 0.5;
	if (!inc.empty()) {
		const double* p0 = inc[0]->p0();
		const double* p1 = inc[0]->p1();
		mx = 0.5 * (p0[0] + p1[0]) - c0[0];
		my = 0.5 * (p0[1] + p1[1]) - c0[1];
		sx = 0.5 * (p1[0] - p0[0]);
		sy = 0.5 * (p1[1] - p0[1]);
		if (std::hypot(sx, sy) < 1.0e-9) {
			sx = 0.5; sy = 0.0;
		}
		if (std::hypot(mx, my) < 1.0e-9) {
			mx = -sy; my = sx;
		}
	}
	std::vector<Pt2> rect = {
		{ mx - sx,  my - sy},
		{ mx + sx,  my + sy},
		{-mx + sx, -my + sy},
		{-mx - sx, -my - sy}
	};
	if (polyArea2(rect) < 0.0) {
		std::reverse(rect.begin(), rect.end());
	}
	outLocalXY.reserve(8);
	for (size_t i = 0; i < rect.size(); ++i) {
		outLocalXY.push_back(rect[i].x);
		outLocalXY.push_back(rect[i].y);
	}
}

}  // namespace

/* ========================================================================= */
/* ElementActiveWriter                                                       */
/* ========================================================================= */

ElementActiveWriter::ElementActiveWriter()
	: m_active(false)
	, m_groupPath()
	, m_elems()
	, m_t(0)
	, m_dsData(HID_INVALID)
	, m_dsStep(HID_INVALID)
	, m_dsTime(HID_INVALID)
	, m_hasPending(false)
	, m_pendStep(0)
	, m_pendTime(0.0)
	, m_pendRow()
{}

ElementActiveWriter::~ElementActiveWriter()
{
	clear();
}

void ElementActiveWriter::releaseHandles()
{
	closeDS(m_dsData);
	closeDS(m_dsStep);
	closeDS(m_dsTime);
}

void ElementActiveWriter::clear()
{
	releaseHandles();
	m_active = false;
	m_groupPath.clear();
	m_elems.clear();
	m_t = 0;
	m_hasPending = false;
	m_pendRow.clear();
}

int ElementActiveWriter::beginStage(detail::ProcessInfo& info,
                                    const std::vector<Element*>& feElems,
                                    bool enabled)
{
	clear();
	if (!enabled || feElems.empty()) {
		return 0;
	}
	if (!info.layout_open) {
		opserr << "LadrunoRecorder error: ON_ELEMENTS/ACTIVE cannot be created outside layout step\n";
		return -1;
	}

	m_elems = feElems;
	std::sort(m_elems.begin(), m_elems.end(), [](const Element* a, const Element* b) {
		return a->getTag() < b->getTag();
	});

	std::vector<int32_t> tags(m_elems.size());
	for (size_t i = 0; i < m_elems.size(); ++i) {
		tags[i] = static_cast<int32_t>(m_elems[i]->getTag());
	}

	std::stringstream ssParent;
	ssParent << "MODEL_STAGE[" << info.current_model_stage_id << "]/RESULTS/ON_ELEMENTS";
	hid_t hParent = H5Gopen2(info.h_file_id, ssParent.str().c_str(), H5P_DEFAULT);
	if (hParent < 0) {
		opserr << "LadrunoRecorder error: could not open " << ssParent.str().c_str() << "\n";
		return -1;
	}

	hid_t hGrp = h5::group::create(
		hParent, "ACTIVE", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
	h5::group::close(hParent);
	if (hGrp < 0) {
		opserr << "LadrunoRecorder error: could not create ON_ELEMENTS/ACTIVE group\n";
		return -1;
	}

	h5::attribute::write(hGrp, "PARTITION_REDUCTION", std::string("NONE"));
	const hsize_t nElems = static_cast<hsize_t>(tags.size());
	bool ok = writeStaticDS(hGrp, "ID", H5T_STD_I32LE, H5T_NATIVE_INT32,
	                        1, &nElems, tags.data(), info.deflate_level);
	m_dsStep = createExtensibleDS(hGrp, "STEP", H5T_STD_I32LE, 1, NULL, 64, info.deflate_level, false);
	m_dsTime = createExtensibleDS(hGrp, "TIME", H5T_IEEE_F64LE, 1, NULL, 64, info.deflate_level, false);
	// Contract 2 minor 4 (C2-ELEM-ACTIVE / X2): shuffle + deflate REQUIRED on ACTIVE mask.
	m_dsData = createExtensibleDS(hGrp, "DATA", H5T_STD_U8LE, 2, &nElems, 1, info.deflate_level, true);
	h5::group::close(hGrp);

	if (!ok || m_dsStep < 0 || m_dsTime < 0 || m_dsData < 0) {
		clear();
		opserr << "LadrunoRecorder error: could not create ON_ELEMENTS/ACTIVE datasets\n";
		return -1;
	}

	m_groupPath = ssParent.str() + "/ACTIVE";
	m_active = true;
	m_t = 0;
	return 0;
}

bool ElementActiveWriter::reacquireHandles(detail::ProcessInfo& info)
{
	if (!m_active || info.h_file_id < 0) return true;
	releaseHandles();
	hid_t hGrp = H5Gopen2(info.h_file_id, m_groupPath.c_str(), H5P_DEFAULT);
	if (hGrp < 0) {
		m_active = false;
		return false;
	}
	m_dsData = H5Dopen2(hGrp, "DATA", H5P_DEFAULT);
	m_dsStep = H5Dopen2(hGrp, "STEP", H5P_DEFAULT);
	m_dsTime = H5Dopen2(hGrp, "TIME", H5P_DEFAULT);
	H5Gclose(hGrp);
	if (m_dsData < 0 || m_dsStep < 0 || m_dsTime < 0) {
		releaseHandles();
		m_active = false;
		return false;
	}
	return true;
}

int ElementActiveWriter::writeRow(int step, double time, const std::vector<uint8_t>& row)
{
	const hsize_t nElems = static_cast<hsize_t>(m_elems.size());
	const int32_t s32 = static_cast<int32_t>(step);
	if (appendSlab(m_dsData, H5T_NATIVE_UINT8, 2, &nElems, m_t, row.data()) < 0) return -1;
	if (appendSlab(m_dsStep, H5T_NATIVE_INT32, 1, NULL, m_t, &s32) < 0) return -1;
	if (appendSlab(m_dsTime, H5T_NATIVE_DOUBLE, 1, NULL, m_t, &time) < 0) return -1;
	++m_t;
	return 0;
}

int ElementActiveWriter::recordStep(detail::ProcessInfo& info)
{
	if (!m_active) return 0;
	std::vector<uint8_t> row(m_elems.size(), 0);
	for (size_t i = 0; i < m_elems.size(); ++i) {
		row[i] = m_elems[i]->isActive() ? 1 : 0;
	}
	if (info.layout_open) {
		m_hasPending = true;
		m_pendStep = info.current_time_step_id;
		m_pendTime = info.current_time_step;
		m_pendRow.swap(row);
		return 0;
	}
	return writeRow(info.current_time_step_id, info.current_time_step, row);
}

void ElementActiveWriter::commitPending(detail::ProcessInfo& /*info*/)
{
	if (!m_active || !m_hasPending) return;
	if (writeRow(m_pendStep, m_pendTime, m_pendRow) < 0) {
		opserr << "LadrunoRecorder error: failed to commit pending ON_ELEMENTS/ACTIVE row\n";
	}
	m_hasPending = false;
	m_pendRow.clear();
}

/* ========================================================================= */
/* AEMStageWriter                                                            */
/* ========================================================================= */

AEMStageWriter::AEMStageWriter()
	: m_hasAEM(false)
	, m_ndim(2)
	, m_stagePrefix()
	, m_t(0)
	, m_blockNodes()
	, m_blockTags()
	, m_ifaces2D()
	, m_ifaces3D()
	, m_blkInc2D()
	, m_blkInc3D()
	, m_lastRot3D()
	, m_rotMismatchWarned(false)
	, m_nRebars(0)
	, m_rbStep(HID_INVALID), m_rbTime(HID_INVALID), m_rbDisp(HID_INVALID)
	, m_rbVel(HID_INVALID), m_rbActiveContacts(HID_INVALID), m_rbActive(HID_INVALID)
	, m_riStep(HID_INVALID), m_riTime(HID_INVALID), m_riDamage(HID_INVALID)
	, m_riSep(HID_INVALID), m_riCrackW(HID_INVALID), m_riForce(HID_INVALID), m_riState(HID_INVALID)
	, m_rrStep(HID_INVALID), m_rrTime(HID_INVALID), m_rrStrain(HID_INVALID)
	, m_rrStress(HID_INVALID), m_rrState(HID_INVALID)
	, m_hasPending(false)
	, m_pending()
{}

AEMStageWriter::~AEMStageWriter()
{
	clear();
}

bool AEMStageWriter::domainHasAEM(Domain* dom,
                                  bool hasRegion,
                                  const std::vector<int>& elemSet)
{
	if (dom == 0) return false;
	if (hasRegion) {
		for (size_t i = 0; i < elemSet.size(); ++i) {
			Element* e = dom->getElement(elemSet[i]);
			if (!e) continue;
			const int ct = e->getClassTag();
			if (ct == ELE_TAG_LadrunoAEMInterface2D || ct == ELE_TAG_LadrunoAEMInterface3D) {
				return true;
			}
		}
		return false;
	}
	ElementIter& it = dom->getElements();
	Element* e = 0;
	while ((e = it()) != 0) {
		const int ct = e->getClassTag();
		if (ct == ELE_TAG_LadrunoAEMInterface2D || ct == ELE_TAG_LadrunoAEMInterface3D) {
			return true;
		}
	}
	return false;
}

void AEMStageWriter::releaseHandles()
{
	closeDS(m_rbStep);
	closeDS(m_rbTime);
	closeDS(m_rbDisp);
	closeDS(m_rbVel);
	closeDS(m_rbActiveContacts);
	closeDS(m_rbActive);
	closeDS(m_riStep);
	closeDS(m_riTime);
	closeDS(m_riDamage);
	closeDS(m_riSep);
	closeDS(m_riCrackW);
	closeDS(m_riForce);
	closeDS(m_riState);
	closeDS(m_rrStep);
	closeDS(m_rrTime);
	closeDS(m_rrStrain);
	closeDS(m_rrStress);
	closeDS(m_rrState);
}

void AEMStageWriter::clear()
{
	releaseHandles();
	m_hasAEM = false;
	m_ndim = 2;
	m_stagePrefix.clear();
	m_t = 0;
	m_blockNodes.clear();
	m_blockTags.clear();
	m_ifaces2D.clear();
	m_ifaces3D.clear();
	m_blkInc2D.clear();
	m_blkInc3D.clear();
	m_lastRot3D.clear();
	m_rotMismatchWarned = false;
	m_nRebars = 0;
	m_hasPending = false;
	m_pending = PendingStep();
}

int AEMStageWriter::beginStage(detail::ProcessInfo& info,
                               bool hasRegion,
                               const std::vector<int>& elemSet,
                               const std::vector<Node*>& modelNodes,
                               const std::string& aemModelPath)
{
	clear();
	if (info.domain == 0) return 0;

	// 1. Collect Mode-A AEM interface elements in the stage scope
	auto considerElem = [&](Element* e) {
		if (!e) return;
		const int ct = e->getClassTag();
		if (ct == ELE_TAG_LadrunoAEMInterface2D) {
			m_ifaces2D.push_back(static_cast<LadrunoAEMInterface2D*>(e));
		} else if (ct == ELE_TAG_LadrunoAEMInterface3D) {
			m_ifaces3D.push_back(static_cast<LadrunoAEMInterface3D*>(e));
		}
	};
	if (hasRegion) {
		for (size_t i = 0; i < elemSet.size(); ++i) {
			considerElem(info.domain->getElement(elemSet[i]));
		}
	} else {
		ElementIter& it = info.domain->getElements();
		Element* e = 0;
		while ((e = it()) != 0) considerElem(e);
	}

	if (m_ifaces2D.empty() && m_ifaces3D.empty()) {
		return 0;
	}
	if (!info.layout_open) {
		opserr << "LadrunoRecorder error: AEM stage cannot be created outside layout step\n";
		clear();
		return -1;
	}
	if (!m_ifaces2D.empty() && !m_ifaces3D.empty()) {
		opserr << "LadrunoRecorder error: stage mixes LadrunoAEMInterface2D and LadrunoAEMInterface3D\n";
		clear();
		return -1;
	}

	m_ndim = (!m_ifaces3D.empty()) ? 3 : 2;
	if (info.num_dimensions != m_ndim) {
		opserr << "LadrunoRecorder error: AEM interface dimension (" << m_ndim
		       << ") disagrees with SPATIAL_DIM (" << info.num_dimensions << ")\n";
		clear();
		return -1;
	}

	// Sort interfaces by strictly increasing Domain Element tag
	std::sort(m_ifaces2D.begin(), m_ifaces2D.end(),
	          [](const LadrunoAEMInterface2D* a, const LadrunoAEMInterface2D* b) {
		          return a->getTag() < b->getTag();
	          });
	std::sort(m_ifaces3D.begin(), m_ifaces3D.end(),
	          [](const LadrunoAEMInterface3D* a, const LadrunoAEMInterface3D* b) {
		          return a->getTag() < b->getTag();
	          });

	// Build MODEL/NODES tag -> Node* lookup (enforces C2-AEM-NODETAG)
	std::map<int, Node*> nodeMap;
	for (size_t i = 0; i < modelNodes.size(); ++i) {
		nodeMap[modelNodes[i]->getTag()] = modelNodes[i];
	}

	// Gather all incident block node tags
	std::set<int> incidentTags;
	if (m_ndim == 2) {
		for (size_t i = 0; i < m_ifaces2D.size(); ++i) {
			const ID& en = m_ifaces2D[i]->getExternalNodes();
			incidentTags.insert(en(0));
			incidentTags.insert(en(1));
		}
	} else {
		for (size_t i = 0; i < m_ifaces3D.size(); ++i) {
			const ID& en = m_ifaces3D[i]->getExternalNodes();
			incidentTags.insert(en(0));
			incidentTags.insert(en(1));
		}
	}

	// 2. Resolve block geometry: Contract 1 (-aemModel) OR 2D synthesized (Y2 refuses 3D!)
	ladruno_aem_io::AEMBlocksModel c1Model;
	std::map<int, const ladruno_aem_io::BlockGeomSpec*> c1ByTag;
	std::string geomSource;
	std::string sourceSetId;
	std::string unitLen = "m", unitForce = "N", unitTime = "s", unitSys;

	if (!aemModelPath.empty()) {
		std::vector<std::string> problems;
		if (ladruno_aem_io::readAEMBlocksModel(aemModelPath, c1Model, problems) != 0) {
			opserr << "LadrunoRecorder error: -aemModel '" << aemModelPath.c_str()
			       << "' failed Contract 1 validation:\n";
			for (size_t p = 0; p < problems.size(); ++p) {
				opserr << "  - " << problems[p].c_str() << "\n";
			}
			clear();
			return -1;
		}
		if (c1Model.ndm != m_ndim) {
			opserr << "LadrunoRecorder error: -aemModel NDM (" << c1Model.ndm
			       << ") != SPATIAL_DIM (" << m_ndim << ")\n";
			clear();
			return -1;
		}
		for (size_t i = 0; i < c1Model.blocks.size(); ++i) {
			const int tag = static_cast<int>(c1Model.blocks[i].id);
			c1ByTag[tag] = &c1Model.blocks[i];
			if (nodeMap.find(tag) != nodeMap.end()) {
				incidentTags.insert(tag);
			}
		}
		for (std::set<int>::const_iterator it = incidentTags.begin(); it != incidentTags.end(); ++it) {
			if (c1ByTag.find(*it) == c1ByTag.end()) {
				opserr << "LadrunoRecorder error: incident AEM block node tag " << *it
				       << " is missing from -aemModel '" << aemModelPath.c_str() << "'\n";
				clear();
				return -1;
			}
		}
		geomSource = "contract1";
		sourceSetId = c1Model.setId;
		unitLen = c1Model.unitLength;
		unitForce = c1Model.unitForce;
		unitTime = c1Model.unitTime;
		unitSys = c1Model.unitSystem;
	} else {
		// Round 14 Y2: 3D Mode-A recording MUST have -aemModel; 3D synthesis is forbidden.
		if (m_ndim == 3) {
			opserr << "LadrunoRecorder error (C2-AEM-GEOM): 3D Mode-A AEM recording requires "
			          "-aemModel <stem>.aem.h5 for exact block polyhedron geometry; "
			          "3D fallback synthesis is forbidden\n";
			clear();
			return -1;
		}
		geomSource = "synthesized";
	}

	// Build sorted block table and tag -> positional index map
	std::map<int, int32_t> tagToIdx;
	for (std::set<int>::const_iterator it = incidentTags.begin(); it != incidentTags.end(); ++it) {
		const int tag = *it;
		if (tag < 0) {
			opserr << "LadrunoRecorder error (C2-AEM-ID): negative AEM block node tag " << tag << "\n";
			clear();
			return -1;
		}
		std::map<int, Node*>::const_iterator nit = nodeMap.find(tag);
		if (nit == nodeMap.end()) {
			opserr << "LadrunoRecorder error (C2-AEM-NODETAG): AEM block node tag " << tag
			       << " is not in MODEL/NODES\n";
			clear();
			return -1;
		}
		tagToIdx[tag] = static_cast<int32_t>(m_blockTags.size());
		m_blockTags.push_back(static_cast<int32_t>(tag));
		m_blockNodes.push_back(nit->second);
	}

	const size_t nb = m_blockTags.size();
	const size_t ni = (m_ndim == 2) ? m_ifaces2D.size() : m_ifaces3D.size();
	if (nb == 0 || ni == 0) {
		clear();
		return 0;
	}

	// Per-block incident lists (preserving ascending interface-tag order)
	if (m_ndim == 2) {
		m_blkInc2D.resize(nb);
		for (size_t i = 0; i < ni; ++i) {
			const ID& en = m_ifaces2D[i]->getExternalNodes();
			m_blkInc2D[static_cast<size_t>(tagToIdx[en(0)])].push_back(m_ifaces2D[i]);
			m_blkInc2D[static_cast<size_t>(tagToIdx[en(1)])].push_back(m_ifaces2D[i]);
		}
	} else {
		m_blkInc3D.resize(nb);
		m_lastRot3D.assign(nb * 3, 0.0);
		for (size_t i = 0; i < ni; ++i) {
			const ID& en = m_ifaces3D[i]->getExternalNodes();
			m_blkInc3D[static_cast<size_t>(tagToIdx[en(0)])].push_back(std::make_pair(m_ifaces3D[i], 0));
			m_blkInc3D[static_cast<size_t>(tagToIdx[en(1)])].push_back(std::make_pair(m_ifaces3D[i], 1));
		}
	}

	// 3. Assemble MODEL/AEM_BLOCKS arrays
	std::vector<double> cent0(nb * static_cast<size_t>(m_ndim), 0.0);
	std::vector<double> mass(nb, 1.0);
	std::vector<double> inertia(nb * (m_ndim == 2 ? 1 : 3), 1.0);
	std::vector<double> thickness(m_ndim == 2 ? nb : 0, 1.0);
	std::vector<int64_t> vOffs(nb + 1, 0);
	std::vector<double> localVerts;

	for (size_t b = 0; b < nb; ++b) {
		const int tag = static_cast<int>(m_blockTags[b]);
		Node* n = m_blockNodes[b];
		const Vector& crds = n->getCrds();
		if (geomSource == "contract1") {
			const ladruno_aem_io::BlockGeomSpec& sp = *c1ByTag[tag];
			for (int d = 0; d < m_ndim; ++d) cent0[b * static_cast<size_t>(m_ndim) + d] = sp.centroid[d];
			mass[b] = sp.mass;
			if (m_ndim == 2) {
				inertia[b] = sp.inertia[0];
				thickness[b] = sp.thickness;
			} else {
				inertia[3 * b + 0] = sp.inertia[0];
				inertia[3 * b + 1] = sp.inertia[1];
				inertia[3 * b + 2] = sp.inertia[2];
			}
			localVerts.insert(localVerts.end(), sp.localVerts.begin(), sp.localVerts.end());
			vOffs[b + 1] = static_cast<int64_t>(localVerts.size() / static_cast<size_t>(m_ndim));
		} else {
			// 2D synthesized
			const double c0[2] = {
				(crds.Size() > 0) ? crds(0) : 0.0,
				(crds.Size() > 1) ? crds(1) : 0.0
			};
			cent0[2 * b + 0] = c0[0];
			cent0[2 * b + 1] = c0[1];
			const Matrix& M = n->getMass();
			double mb = 1.0;
			if (M.noRows() >= 1 && M.noCols() >= 1 && M(0, 0) > 0.0) mb = M(0, 0);
			else if (M.noRows() >= 2 && M.noCols() >= 2 && M(1, 1) > 0.0) mb = M(1, 1);
			double iz = 1.0;
			if (M.noRows() >= 3 && M.noCols() >= 3 && M(2, 2) > 0.0) iz = M(2, 2);
			mass[b] = mb;
			inertia[b] = iz;
			thickness[b] = (!m_blkInc2D[b].empty() && m_blkInc2D[b][0]->thickness() > 0.0)
				? m_blkInc2D[b][0]->thickness() : 1.0;
			std::vector<double> lv;
			synthesizeBlockPoly2D(c0, m_blkInc2D[b], lv);
			localVerts.insert(localVerts.end(), lv.begin(), lv.end());
			vOffs[b + 1] = static_cast<int64_t>(localVerts.size() / 2);
		}
	}

	// 4. Assemble MODEL/AEM_INTERFACES and optional MODEL/AEM_REBARS
	std::vector<int32_t> ifcTags(ni);
	std::vector<int32_t> blkPairs(ni * 2);
	std::vector<double> faceSegs(m_ndim == 2 ? ni * 4 : 0);
	std::vector<double> faceQuads(m_ndim == 3 ? ni * 12 : 0);
	std::vector<int32_t> numSprings(ni);

	std::vector<int32_t> rebIds, rebIfaceIdx;
	std::vector<double> rebAnchor0, rebAxis0, rebArea;

	if (m_ndim == 2) {
		for (size_t i = 0; i < ni; ++i) {
			LadrunoAEMInterface2D* e = m_ifaces2D[i];
			ifcTags[i] = static_cast<int32_t>(e->getTag());
			const ID& en = e->getExternalNodes();
			blkPairs[2 * i + 0] = tagToIdx[en(0)];
			blkPairs[2 * i + 1] = tagToIdx[en(1)];
			const double* p0 = e->p0();
			const double* p1 = e->p1();
			faceSegs[4 * i + 0] = p0[0];
			faceSegs[4 * i + 1] = p0[1];
			faceSegs[4 * i + 2] = p1[0];
			faceSegs[4 * i + 3] = p1[1];
			numSprings[i] = static_cast<int32_t>(std::max(1, e->nSprings()));

			const std::vector<LadrunoAEMInterface2D::RebarInput>& rbs = e->rebarInputs();
			for (size_t r = 0; r < rbs.size(); ++r) {
				const double alen = std::hypot(rbs[r].axis[0], rbs[r].axis[1]);
				if (!(alen > 0.0) || !(rbs[r].area > 0.0)) continue;
				rebIds.push_back(static_cast<int32_t>(rebIds.size()));
				rebIfaceIdx.push_back(static_cast<int32_t>(i));
				rebAnchor0.push_back(rbs[r].pt[0]);
				rebAnchor0.push_back(rbs[r].pt[1]);
				rebAxis0.push_back(rbs[r].axis[0] / alen);
				rebAxis0.push_back(rbs[r].axis[1] / alen);
				rebArea.push_back(rbs[r].area);
			}
		}
	} else {
		for (size_t i = 0; i < ni; ++i) {
			LadrunoAEMInterface3D* e = m_ifaces3D[i];
			ifcTags[i] = static_cast<int32_t>(e->getTag());
			const ID& en = e->getExternalNodes();
			blkPairs[2 * i + 0] = tagToIdx[en(0)];
			blkPairs[2 * i + 1] = tagToIdx[en(1)];
			const double* fq = e->faceQuad0();
			for (int c = 0; c < 12; ++c) faceQuads[12 * i + static_cast<size_t>(c)] = fq[c];
			numSprings[i] = static_cast<int32_t>(std::max(1, e->numSprings()));

			const std::vector<LadrunoAEMInterface3D::RebarInput3D>& rbs = e->rebarInputs();
			for (size_t r = 0; r < rbs.size(); ++r) {
				const double alen = LadrunoAEMKernel3D::norm3(rbs[r].axis);
				if (!(alen > 1.0e-12) || !(rbs[r].area > 0.0)) continue;
				rebIds.push_back(static_cast<int32_t>(rebIds.size()));
				rebIfaceIdx.push_back(static_cast<int32_t>(i));
				rebAnchor0.push_back(rbs[r].pt[0]);
				rebAnchor0.push_back(rbs[r].pt[1]);
				rebAnchor0.push_back(rbs[r].pt[2]);
				rebAxis0.push_back(rbs[r].axis[0] / alen);
				rebAxis0.push_back(rbs[r].axis[1] / alen);
				rebAxis0.push_back(rbs[r].axis[2] / alen);
				rebArea.push_back(rbs[r].area);
			}
		}
	}
	m_nRebars = rebIds.size();

	// 5. Write HDF5 MODEL/AEM_* and create extensible RESULTS/ON_AEM_* groups
	std::stringstream ssStage;
	ssStage << "MODEL_STAGE[" << info.current_model_stage_id << "]";
	m_stagePrefix = ssStage.str();

	const std::string modelPath = m_stagePrefix + "/MODEL";
	const std::string resPath = m_stagePrefix + "/RESULTS";
	hid_t hModel = H5Gopen2(info.h_file_id, modelPath.c_str(), H5P_DEFAULT);
	hid_t hRes = H5Gopen2(info.h_file_id, resPath.c_str(), H5P_DEFAULT);
	if (hModel < 0 || hRes < 0) {
		if (hModel >= 0) H5Gclose(hModel);
		if (hRes >= 0) H5Gclose(hRes);
		clear();
		return -1;
	}

	const int cmp = info.deflate_level;
	bool ok = true;

	// MODEL/AEM_BLOCKS
	{
		hid_t mb = h5::group::create(hModel, "AEM_BLOCKS", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (mb >= 0);
		if (ok) {
			h5::attribute::write(mb, "UNIT_LENGTH", unitLen);
			h5::attribute::write(mb, "UNIT_FORCE", unitForce);
			h5::attribute::write(mb, "UNIT_TIME", unitTime);
			if (!unitSys.empty()) h5::attribute::write(mb, "UNIT_SYSTEM", unitSys);
			h5::attribute::write(mb, "GEOMETRY_SOURCE", geomSource);
			if (!sourceSetId.empty()) h5::attribute::write(mb, "SOURCE_SET_ID", sourceSetId);

			const hsize_t dNb = static_cast<hsize_t>(nb);
			const hsize_t dCent[2] = {dNb, static_cast<hsize_t>(m_ndim)};
			const hsize_t dOff = static_cast<hsize_t>(nb + 1);
			const hsize_t dVerts[2] = {static_cast<hsize_t>(localVerts.size() / static_cast<size_t>(m_ndim)),
			                           static_cast<hsize_t>(m_ndim)};
			ok = ok && writeStaticDS(mb, "ID", H5T_STD_I32LE, H5T_NATIVE_INT32, 1, &dNb, m_blockTags.data(), cmp);
			ok = ok && writeStaticDS(mb, "CENTROID0", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dCent, cent0.data(), cmp);
			ok = ok && writeStaticDS(mb, "MASS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, &dNb, mass.data(), cmp);
			if (m_ndim == 2) {
				ok = ok && writeStaticDS(mb, "INERTIA", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, &dNb, inertia.data(), cmp);
				ok = ok && writeStaticDS(mb, "THICKNESS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, &dNb, thickness.data(), cmp);
			} else {
				const hsize_t dIn3[2] = {dNb, 3};
				ok = ok && writeStaticDS(mb, "INERTIA", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dIn3, inertia.data(), cmp);
			}
			ok = ok && writeStaticDS(mb, "VERTEX_OFFSETS", H5T_STD_I64LE, H5T_NATIVE_INT64, 1, &dOff, vOffs.data(), cmp);
			ok = ok && writeStaticDS(mb, "LOCAL_VERTICES", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dVerts, localVerts.data(), cmp);
			h5::group::close(mb);
		}
	}

	// MODEL/AEM_INTERFACES
	if (ok) {
		hid_t mi = h5::group::create(hModel, "AEM_INTERFACES", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (mi >= 0);
		if (ok) {
			const hsize_t dNi = static_cast<hsize_t>(ni);
			const hsize_t dBP[2] = {dNi, 2};
			ok = ok && writeStaticDS(mi, "ID", H5T_STD_I32LE, H5T_NATIVE_INT32, 1, &dNi, ifcTags.data(), cmp);
			ok = ok && writeStaticDS(mi, "BLOCK_PAIRS", H5T_STD_I32LE, H5T_NATIVE_INT32, 2, dBP, blkPairs.data(), cmp);
			if (m_ndim == 2) {
				const hsize_t dFS[2] = {dNi, 4};
				ok = ok && writeStaticDS(mi, "FACE_SEGMENTS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dFS, faceSegs.data(), cmp);
			} else {
				const hsize_t dFQ[2] = {dNi, 12};
				ok = ok && writeStaticDS(mi, "FACE_QUADS", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dFQ, faceQuads.data(), cmp);
			}
			ok = ok && writeStaticDS(mi, "NUM_SPRINGS", H5T_STD_I32LE, H5T_NATIVE_INT32, 1, &dNi, numSprings.data(), cmp);
			h5::group::close(mi);
		}
	}

	// Optional MODEL/AEM_REBARS
	if (ok && m_nRebars > 0) {
		hid_t mr = h5::group::create(hModel, "AEM_REBARS", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (mr >= 0);
		if (ok) {
			const hsize_t dNr = static_cast<hsize_t>(m_nRebars);
			const hsize_t dR2[2] = {dNr, static_cast<hsize_t>(m_ndim)};
			ok = ok && writeStaticDS(mr, "ID", H5T_STD_I32LE, H5T_NATIVE_INT32, 1, &dNr, rebIds.data(), cmp);
			ok = ok && writeStaticDS(mr, "IFACE_INDEX", H5T_STD_I32LE, H5T_NATIVE_INT32, 1, &dNr, rebIfaceIdx.data(), cmp);
			ok = ok && writeStaticDS(mr, "ANCHOR0", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dR2, rebAnchor0.data(), cmp);
			ok = ok && writeStaticDS(mr, "AXIS0", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dR2, rebAxis0.data(), cmp);
			ok = ok && writeStaticDS(mr, "AREA", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 1, &dNr, rebArea.data(), cmp);
			h5::group::close(mr);
		}
	}

	// RESULTS/ON_AEM_BLOCKS
	if (ok) {
		hid_t rb = h5::group::create(hRes, "ON_AEM_BLOCKS", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (rb >= 0);
		if (ok) {
			h5::attribute::write(rb, "PARTITION_REDUCTION", std::string("NONE"));
			const hsize_t ndof = (m_ndim == 2) ? 3 : 6;
			const hsize_t bTail2[2] = {static_cast<hsize_t>(nb), ndof};
			const hsize_t bTail1[1] = {static_cast<hsize_t>(nb)};
			m_rbStep = createExtensibleDS(rb, "STEP", H5T_STD_I32LE, 1, NULL, 64, cmp, false);
			m_rbTime = createExtensibleDS(rb, "TIME", H5T_IEEE_F64LE, 1, NULL, 64, cmp, false);
			m_rbDisp = createExtensibleDS(rb, "DISPLACEMENT", H5T_IEEE_F64LE, 3, bTail2, 1, cmp, false);
			m_rbVel = createExtensibleDS(rb, "VELOCITY", H5T_IEEE_F64LE, 3, bTail2, 1, cmp, false);
			m_rbActiveContacts = createExtensibleDS(rb, "ACTIVE_CONTACTS", H5T_STD_I32LE, 1, NULL, 64, cmp, false);
			// Contract 2 minor 4 (C2-AEM-ACTIVE / X2): shuffle + deflate REQUIRED.
			m_rbActive = createExtensibleDS(rb, "ACTIVE", H5T_STD_U8LE, 2, bTail1, 1, cmp, true);
			if (m_rbDisp >= 0) {
				h5::attribute::write(m_rbDisp, "COMPONENTS",
					std::string(m_ndim == 2 ? "ux,uy,rz" : "ux,uy,uz,rx,ry,rz"));
			}
			if (m_rbVel >= 0) {
				h5::attribute::write(m_rbVel, "COMPONENTS",
					std::string(m_ndim == 2 ? "vx,vy,wz" : "vx,vy,vz,wx,wy,wz"));
			}
			ok = (m_rbStep >= 0 && m_rbTime >= 0 && m_rbDisp >= 0 &&
			      m_rbVel >= 0 && m_rbActiveContacts >= 0 && m_rbActive >= 0);
			h5::group::close(rb);
		}
	}

	// RESULTS/ON_AEM_INTERFACES
	if (ok) {
		hid_t ri = h5::group::create(hRes, "ON_AEM_INTERFACES", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (ri >= 0);
		if (ok) {
			h5::attribute::write(ri, "PARTITION_REDUCTION", std::string("NONE"));
			const hsize_t nf = (m_ndim == 2) ? 3 : 6;
			const hsize_t iTail1[1] = {static_cast<hsize_t>(ni)};
			const hsize_t iTail2[2] = {static_cast<hsize_t>(ni), nf};
			m_riStep = createExtensibleDS(ri, "STEP", H5T_STD_I32LE, 1, NULL, 64, cmp, false);
			m_riTime = createExtensibleDS(ri, "TIME", H5T_IEEE_F64LE, 1, NULL, 64, cmp, false);
			m_riDamage = createExtensibleDS(ri, "DAMAGE", H5T_IEEE_F64LE, 2, iTail1, 1, cmp, false);
			m_riSep = createExtensibleDS(ri, "SEPARATED", H5T_STD_U8LE, 2, iTail1, 1, cmp, false);
			m_riCrackW = createExtensibleDS(ri, "CRACK_WIDTH", H5T_IEEE_F64LE, 2, iTail1, 1, cmp, false);
			m_riForce = createExtensibleDS(ri, "FORCE", H5T_IEEE_F64LE, 3, iTail2, 1, cmp, false);
			m_riState = createExtensibleDS(ri, "STATE_CODE", H5T_STD_U8LE, 2, iTail1, 1, cmp, false);
			if (m_riForce >= 0) {
				h5::attribute::write(m_riForce, "COMPONENTS",
					std::string(m_ndim == 2 ? "N,V,M" : "N,V1,V2,T,M1,M2"));
			}
			ok = (m_riStep >= 0 && m_riTime >= 0 && m_riDamage >= 0 &&
			      m_riSep >= 0 && m_riCrackW >= 0 && m_riForce >= 0 && m_riState >= 0);
			h5::group::close(ri);
		}
	}

	// Optional RESULTS/ON_AEM_REBARS
	if (ok && m_nRebars > 0) {
		hid_t rr = h5::group::create(hRes, "ON_AEM_REBARS", H5P_DEFAULT, info.h_group_proplist, H5P_DEFAULT);
		ok = (rr >= 0);
		if (ok) {
			h5::attribute::write(rr, "PARTITION_REDUCTION", std::string("NONE"));
			const hsize_t rTail1[1] = {static_cast<hsize_t>(m_nRebars)};
			m_rrStep = createExtensibleDS(rr, "STEP", H5T_STD_I32LE, 1, NULL, 64, cmp, false);
			m_rrTime = createExtensibleDS(rr, "TIME", H5T_IEEE_F64LE, 1, NULL, 64, cmp, false);
			m_rrStrain = createExtensibleDS(rr, "STRAIN", H5T_IEEE_F64LE, 2, rTail1, 1, cmp, false);
			m_rrStress = createExtensibleDS(rr, "STRESS", H5T_IEEE_F64LE, 2, rTail1, 1, cmp, false);
			m_rrState = createExtensibleDS(rr, "STATE_CODE", H5T_STD_U8LE, 2, rTail1, 1, cmp, false);
			ok = (m_rrStep >= 0 && m_rrTime >= 0 && m_rrStrain >= 0 && m_rrStress >= 0 && m_rrState >= 0);
			h5::group::close(rr);
		}
	}

	H5Gclose(hRes);
	H5Gclose(hModel);

	if (!ok) {
		clear();
		opserr << "LadrunoRecorder error: failed creating AEM minor-4 datasets\n";
		return -1;
	}

	m_hasAEM = true;
	m_t = 0;
	return 0;
}

bool AEMStageWriter::reacquireHandles(detail::ProcessInfo& info)
{
	if (!m_hasAEM || info.h_file_id < 0) return true;
	releaseHandles();

	const std::string rbPath = m_stagePrefix + "/RESULTS/ON_AEM_BLOCKS";
	const std::string riPath = m_stagePrefix + "/RESULTS/ON_AEM_INTERFACES";
	hid_t rb = H5Gopen2(info.h_file_id, rbPath.c_str(), H5P_DEFAULT);
	hid_t ri = H5Gopen2(info.h_file_id, riPath.c_str(), H5P_DEFAULT);
	if (rb < 0 || ri < 0) {
		if (rb >= 0) H5Gclose(rb);
		if (ri >= 0) H5Gclose(ri);
		m_hasAEM = false;
		return false;
	}
	m_rbStep = H5Dopen2(rb, "STEP", H5P_DEFAULT);
	m_rbTime = H5Dopen2(rb, "TIME", H5P_DEFAULT);
	m_rbDisp = H5Dopen2(rb, "DISPLACEMENT", H5P_DEFAULT);
	m_rbVel = H5Dopen2(rb, "VELOCITY", H5P_DEFAULT);
	m_rbActiveContacts = H5Dopen2(rb, "ACTIVE_CONTACTS", H5P_DEFAULT);
	m_rbActive = H5Dopen2(rb, "ACTIVE", H5P_DEFAULT);
	H5Gclose(rb);

	m_riStep = H5Dopen2(ri, "STEP", H5P_DEFAULT);
	m_riTime = H5Dopen2(ri, "TIME", H5P_DEFAULT);
	m_riDamage = H5Dopen2(ri, "DAMAGE", H5P_DEFAULT);
	m_riSep = H5Dopen2(ri, "SEPARATED", H5P_DEFAULT);
	m_riCrackW = H5Dopen2(ri, "CRACK_WIDTH", H5P_DEFAULT);
	m_riForce = H5Dopen2(ri, "FORCE", H5P_DEFAULT);
	m_riState = H5Dopen2(ri, "STATE_CODE", H5P_DEFAULT);
	H5Gclose(ri);

	bool ok = (m_rbStep >= 0 && m_rbTime >= 0 && m_rbDisp >= 0 && m_rbVel >= 0 &&
	           m_rbActiveContacts >= 0 && m_rbActive >= 0 &&
	           m_riStep >= 0 && m_riTime >= 0 && m_riDamage >= 0 && m_riSep >= 0 &&
	           m_riCrackW >= 0 && m_riForce >= 0 && m_riState >= 0);

	if (ok && m_nRebars > 0) {
		const std::string rrPath = m_stagePrefix + "/RESULTS/ON_AEM_REBARS";
		hid_t rr = H5Gopen2(info.h_file_id, rrPath.c_str(), H5P_DEFAULT);
		if (rr < 0) {
			ok = false;
		} else {
			m_rrStep = H5Dopen2(rr, "STEP", H5P_DEFAULT);
			m_rrTime = H5Dopen2(rr, "TIME", H5P_DEFAULT);
			m_rrStrain = H5Dopen2(rr, "STRAIN", H5P_DEFAULT);
			m_rrStress = H5Dopen2(rr, "STRESS", H5P_DEFAULT);
			m_rrState = H5Dopen2(rr, "STATE_CODE", H5P_DEFAULT);
			H5Gclose(rr);
			ok = (m_rrStep >= 0 && m_rrTime >= 0 && m_rrStrain >= 0 && m_rrStress >= 0 && m_rrState >= 0);
		}
	}
	if (!ok) {
		releaseHandles();
		m_hasAEM = false;
		return false;
	}
	return true;
}

int AEMStageWriter::writeStep(const PendingStep& ps)
{
	const size_t nb = m_blockTags.size();
	const size_t ni = (m_ndim == 2) ? m_ifaces2D.size() : m_ifaces3D.size();
	const hsize_t ndof = (m_ndim == 2) ? 3 : 6;
	const hsize_t bTail2[2] = {static_cast<hsize_t>(nb), ndof};
	const hsize_t bTail1[1] = {static_cast<hsize_t>(nb)};
	const hsize_t iTail1[1] = {static_cast<hsize_t>(ni)};
	const hsize_t iTail2[2] = {static_cast<hsize_t>(ni), ndof};
	const int32_t s32 = static_cast<int32_t>(ps.step);

	// Payloads BEFORE STEP/TIME for SWMR crash consistency
	if (appendSlab(m_rbDisp, H5T_NATIVE_DOUBLE, 3, bTail2, m_t, ps.blkDisp.data()) < 0) return -1;
	if (appendSlab(m_rbVel, H5T_NATIVE_DOUBLE, 3, bTail2, m_t, ps.blkVel.data()) < 0) return -1;
	if (appendSlab(m_rbActiveContacts, H5T_NATIVE_INT32, 1, NULL, m_t, &ps.activeContacts) < 0) return -1;
	if (appendSlab(m_rbActive, H5T_NATIVE_UINT8, 2, bTail1, m_t, ps.blkActive.data()) < 0) return -1;
	if (appendSlab(m_rbStep, H5T_NATIVE_INT32, 1, NULL, m_t, &s32) < 0) return -1;
	if (appendSlab(m_rbTime, H5T_NATIVE_DOUBLE, 1, NULL, m_t, &ps.time) < 0) return -1;

	if (appendSlab(m_riDamage, H5T_NATIVE_DOUBLE, 2, iTail1, m_t, ps.ifcDamage.data()) < 0) return -1;
	if (appendSlab(m_riSep, H5T_NATIVE_UINT8, 2, iTail1, m_t, ps.ifcSep.data()) < 0) return -1;
	if (appendSlab(m_riCrackW, H5T_NATIVE_DOUBLE, 2, iTail1, m_t, ps.ifcCrackW.data()) < 0) return -1;
	if (appendSlab(m_riForce, H5T_NATIVE_DOUBLE, 3, iTail2, m_t, ps.ifcForce.data()) < 0) return -1;
	if (appendSlab(m_riState, H5T_NATIVE_UINT8, 2, iTail1, m_t, ps.ifcState.data()) < 0) return -1;
	if (appendSlab(m_riStep, H5T_NATIVE_INT32, 1, NULL, m_t, &s32) < 0) return -1;
	if (appendSlab(m_riTime, H5T_NATIVE_DOUBLE, 1, NULL, m_t, &ps.time) < 0) return -1;

	if (m_nRebars > 0) {
		const hsize_t rTail1[1] = {static_cast<hsize_t>(m_nRebars)};
		if (appendSlab(m_rrStrain, H5T_NATIVE_DOUBLE, 2, rTail1, m_t, ps.rebStrain.data()) < 0) return -1;
		if (appendSlab(m_rrStress, H5T_NATIVE_DOUBLE, 2, rTail1, m_t, ps.rebStress.data()) < 0) return -1;
		if (appendSlab(m_rrState, H5T_NATIVE_UINT8, 2, rTail1, m_t, ps.rebState.data()) < 0) return -1;
		if (appendSlab(m_rrStep, H5T_NATIVE_INT32, 1, NULL, m_t, &s32) < 0) return -1;
		if (appendSlab(m_rrTime, H5T_NATIVE_DOUBLE, 1, NULL, m_t, &ps.time) < 0) return -1;
	}

	++m_t;
	return 0;
}

int AEMStageWriter::recordStep(detail::ProcessInfo& info)
{
	if (!m_hasAEM) return 0;

	const size_t nb = m_blockTags.size();
	const size_t ni = (m_ndim == 2) ? m_ifaces2D.size() : m_ifaces3D.size();
	const size_t ndof = (m_ndim == 2) ? 3 : 6;

	PendingStep ps;
	ps.step = info.current_time_step_id;
	ps.time = info.current_time_step;
	ps.blkDisp.assign(nb * ndof, 0.0);
	ps.blkVel.assign(nb * ndof, 0.0);
	ps.blkActive.assign(nb, 1);
	ps.activeContacts = 0;

	if (m_ndim == 2) {
		for (size_t b = 0; b < nb; ++b) {
			Node* n = m_blockNodes[b];
			const Vector& u = n->getDisp();
			const Vector& v = n->getVel();
			for (size_t d = 0; d < 3; ++d) {
				ps.blkDisp[3 * b + d] = (static_cast<int>(d) < u.Size()) ? u(static_cast<int>(d)) : 0.0;
				ps.blkVel[3 * b + d] = (static_cast<int>(d) < v.Size()) ? v(static_cast<int>(d)) : 0.0;
			}
			// Block is active unless it has incident interfaces and ALL of them are deactivated.
			if (!m_blkInc2D[b].empty()) {
				bool anyActive = false;
				for (size_t k = 0; k < m_blkInc2D[b].size(); ++k) {
					if (m_blkInc2D[b][k]->isActive()) {
						anyActive = true;
						break;
					}
				}
				ps.blkActive[b] = anyActive ? 1 : 0;
			}
		}

		ps.ifcDamage.resize(ni);
		ps.ifcSep.resize(ni);
		ps.ifcCrackW.resize(ni);
		ps.ifcForce.assign(ni * 3, 0.0);
		ps.ifcState.resize(ni);
		ps.rebStrain.reserve(m_nRebars);
		ps.rebStress.reserve(m_nRebars);
		ps.rebState.reserve(m_nRebars);

		std::vector<LadrunoAEMKernel2D::RebarDiag2D> rdiag;
		for (size_t i = 0; i < ni; ++i) {
			const LadrunoAEMInterface2D* e = m_ifaces2D[i];
			double dmg = e->committedDamage();
			if (dmg < 0.0) dmg = 0.0;
			if (dmg > 1.0) dmg = 1.0;
			ps.ifcDamage[i] = dmg;
			ps.ifcSep[i] = e->committedSeparated() ? 1 : 0;
			double cw = e->committedCrackWidth();
			ps.ifcCrackW[i] = (cw > 0.0) ? cw : 0.0;
			e->committedResultantForce(&ps.ifcForce[3 * i]);
			ps.ifcState[i] = e->committedStateCode();

			if (m_nRebars > 0 && !e->rebarInputs().empty()) {
				e->committedRebarStates(rdiag);
				for (size_t r = 0; r < rdiag.size(); ++r) {
					ps.rebStrain.push_back(rdiag[r].strain);
					ps.rebStress.push_back(rdiag[r].stress);
					ps.rebState.push_back(rdiag[r].stateCode);
				}
			}
		}
	} else {
		// 3D Mode A (Round 14 Y1): read qCommit_ from the lowest-tag active
		// incident LadrunoAEMInterface3D; verify all active incident copies
		// agree to 1 - |dot| <= 1e-10; ACTIVE == 0 when none remain active.
		for (size_t b = 0; b < nb; ++b) {
			Node* n = m_blockNodes[b];
			const Vector& u = n->getDisp();
			const Vector& v = n->getVel();
			for (size_t d = 0; d < 3; ++d) {
				ps.blkDisp[6 * b + d] = (static_cast<int>(d) < u.Size()) ? u(static_cast<int>(d)) : 0.0;
			}
			for (size_t d = 0; d < 6; ++d) {
				ps.blkVel[6 * b + d] = (static_cast<int>(d) < v.Size()) ? v(static_cast<int>(d)) : 0.0;
			}

			const auto& inc = m_blkInc3D[b];
			bool foundActive = false;
			int firstTag = -1;
			LadrunoAEMKernel3D::Versor qRef;
			for (size_t k = 0; k < inc.size(); ++k) {
				LadrunoAEMInterface3D* e = inc[k].first;
				if (!e->isActive()) continue;
				const LadrunoAEMKernel3D::Versor& qk = e->qCommit(inc[k].second);
				if (!foundActive) {
					foundActive = true;
					firstTag = e->getTag();
					qRef = qk;
				} else {
					const double dot = std::fabs(
						qRef.w * qk.w + qRef.x * qk.x + qRef.y * qk.y + qRef.z * qk.z);
					if (1.0 - dot > 1.0e-10 && !m_rotMismatchWarned) {
						m_rotMismatchWarned = true;
						opserr << "WARNING LadrunoRecorder (AEM 3D Y1): block "
						       << m_blockTags[b]
						       << " orientation mismatch between active interfaces "
						       << firstTag << " and " << e->getTag()
						       << " (1 - |dot| = " << (1.0 - dot) << " > 1e-10)\n";
					}
				}
			}

			if (foundActive) {
				ps.blkActive[b] = 1;
				double rv[3] = {0.0, 0.0, 0.0};
				LadrunoAEMKernel3D::vecFromVersor(qRef, rv);
				for (int c = 0; c < 3; ++c) {
					m_lastRot3D[3 * b + static_cast<size_t>(c)] = rv[c];
					ps.blkDisp[6 * b + 3 + static_cast<size_t>(c)] = rv[c];
				}
			} else {
				ps.blkActive[b] = inc.empty() ? 1 : 0;
				for (int c = 0; c < 3; ++c) {
					ps.blkDisp[6 * b + 3 + static_cast<size_t>(c)] =
						m_lastRot3D[3 * b + static_cast<size_t>(c)];
				}
			}
		}

		ps.ifcDamage.resize(ni);
		ps.ifcSep.resize(ni);
		ps.ifcCrackW.resize(ni);
		ps.ifcForce.assign(ni * 6, 0.0);
		ps.ifcState.resize(ni);
		ps.rebStrain.reserve(m_nRebars);
		ps.rebStress.reserve(m_nRebars);
		ps.rebState.reserve(m_nRebars);

		std::vector<LadrunoAEMKernel3D::RebarDiag3D> rdiag;
		for (size_t i = 0; i < ni; ++i) {
			const LadrunoAEMInterface3D* e = m_ifaces3D[i];
			double dmg = e->committedDamage();
			if (dmg < 0.0) dmg = 0.0;
			if (dmg > 1.0) dmg = 1.0;
			ps.ifcDamage[i] = dmg;
			ps.ifcSep[i] = e->committedSeparated() ? 1 : 0;
			double cw = e->committedCrackWidth();
			ps.ifcCrackW[i] = (cw > 0.0) ? cw : 0.0;
			e->committedResultantForce(&ps.ifcForce[6 * i]);
			ps.ifcState[i] = e->committedStateCode();

			if (m_nRebars > 0 && !e->rebarInputs().empty()) {
				e->committedRebarStates(rdiag);
				for (size_t r = 0; r < rdiag.size(); ++r) {
					ps.rebStrain.push_back(rdiag[r].strain);
					ps.rebStress.push_back(rdiag[r].stress);
					ps.rebState.push_back(rdiag[r].stateCode);
				}
			}
		}
	}

	if (info.layout_open) {
		m_hasPending = true;
		m_pending = std::move(ps);
		return 0;
	}
	return writeStep(ps);
}

void AEMStageWriter::commitPending(detail::ProcessInfo& /*info*/)
{
	if (!m_hasAEM || !m_hasPending) return;
	if (writeStep(m_pending) < 0) {
		opserr << "LadrunoRecorder error: failed to commit pending AEM minor-4 step\n";
	}
	m_hasPending = false;
	m_pending = PendingStep();
}

}  // namespace ladruno
