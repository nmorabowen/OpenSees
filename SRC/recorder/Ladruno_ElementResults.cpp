/* ********************************************************************** **
**  Ladruno recorder — Ladruno_ElementResults.cpp                      **
**  ElementResultSource adapter implementation (Phase 3, Step 2/3).       **
**                                                                        **
**  Wraps one already-built (header, response-collection) bucket — the    **
**  output of the orchestrator's initElementRecorders port — as a         **
**  ladruno::ResultSource. evaluate() reproduces the frozen                  **
**  recordResultsOnElements per-step packing [nElems x NUM_COLUMNS]       **
**  byte-for-byte (1e-12 parity gate). buildSchema() turns the            **
**  OutputDescriptorHeader into the ResultSchema + carries the            **
**  COLUMN_MAP-equivalent metadata (schema §7.2) for the recorder to      **
**  persist after the sink creates the result group.                       **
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

#include "Ladruno_ElementResults.h"

#include <limits>
#include <sstream>
#include <ElementResponse.h>             // Ladruno WP-307: per-row opt-in
#include <LadrunoThreads.h>             // Ladruno WP-307: the WP-192 parallel-for
#include <profiler/Profiler.h>          // Ladruno WP-307: deep() gate

namespace ladruno {

	ElementResultSource::ElementResultSource(const std::vector<std::string>& request,
		const detail::element::OutputDescriptorHeader& header,
		detail::element::OutputResponseCollection& bucket)
		: m_header(header)
		, m_bucket(bucket)
		, m_size_warned(false)   // Ladruno: one-shot latch for the size-mismatch diagnostic
	{
		// Row identity = the element tag of each response in the bucket (matches
		// the frozen recordResultsOnElements ID dataset order).
		m_ids.resize(m_bucket.items.size());
		for (size_t i = 0; i < m_bucket.items.size(); ++i)
			m_ids[i] = m_bucket.items[i].element->getTag();
		buildSchema(request);
	}

	void ElementResultSource::buildSchema(const std::vector<std::string>& request)
	{
		// The on-disk group name is the per-bucket dir_name produced by the
		// orchestrator (e.g. "204-FourNodeQuad[201:0:0]"), nested under the
		// per-result display name (e.g. "force" / "stress"). The recorder pairs
		// this source with a StreamingSink(OnElements) whose family root is
		// ON_ELEMENTS; the source name therefore embeds "<display>/<bucket>".
		std::stringstream ss_disp;
		for (size_t i = 0; i < request.size(); ++i) {
			if (i > 0) ss_disp << ".";
			ss_disp << request[i];
		}
		m_schema.display_name = ss_disp.str();
		// name = "<result_display>/<bucket_dir>" so the sink lands it at
		// ON_ELEMENTS/<result_display>/<bucket_dir>.
		std::stringstream ss_name;
		ss_name << m_schema.display_name << "/" << m_bucket.dir_name;
		m_schema.name = ss_name.str();

		// Element results: components/dimension are not a single CSV — the column
		// structure lives in the COLUMN_MAP (written separately by the recorder).
		// num_components is the flat NUM_COLUMNS so the sink writes [nElem x NCOL].
		m_schema.components_csv = "";
		m_schema.dimension = "";
		m_schema.description = "";
		m_schema.num_components = m_header.num_columns;
		m_schema.result_type = detail::ResultType::Generic;
		m_schema.data_type = detail::ResultDataType::Scalar;
	}

	namespace {
		// Ladruno WP-307: one row of the collect. Returns the width the response
		// produced; a mismatched row is NaN-filled here and reported by the caller
		// (never from a worker: Element.h contract item 4).
		int collectRow(Response* response, int num_columns, double* row)
		{
			response->getResponse();
			const Vector& data = response->getInformation().getData();
			const int got = data.Size();
			if (got != num_columns) {
				for (int j = 0; j < num_columns; ++j)
					row[j] = std::numeric_limits<double>::quiet_NaN();
				return got;
			}
			for (int j = 0; j < num_columns; ++j)
				row[j] = data[j];
			return got;
		}

		struct CollectCtx {
			detail::element::OutputResponse* items;
			double* buffer;
			int* row_size;
			int num_columns;
			int first;
		};
		int collectBody(int k, void* c)
		{
			CollectCtx* x = (CollectCtx*)c;
			const int i = x->first + k;
			x->row_size[i] = collectRow(x->items[i].response, x->num_columns,
				x->buffer + (size_t)i * (size_t)x->num_columns);
			return 0;
		}
	}

	// Ladruno WP-307: how many threads the collect may use (1 = serial). The
	// WP-192 gates as WP-196 applies them (requested count, OpenMP, the MPI
	// hybrid acknowledgement, the LADRUNO_THREADS_LOOPS bit 32, a plain Domain,
	// no deep profiler), plus at least two opted-in rows.
	int ElementResultSource::collectThreads(const detail::ProcessInfo& info)
	{
		const char* why = 0;
		const int n = ladruno_loopThreads(&why);
		if (n <= 1)
			return 1;
		if (!ladruno_loopEnabled(LADRUNO_LOOP_RECORD))
			return 1;
		if (info.domain == 0 || info.domain->ladrunoThreadedUpdateAllowed() == false)
			return 1;
		if (ops_profiler::theProfiler().deep())
			return 1;

		const size_t num_rows = m_bucket.items.size();
		bool same = m_safe_for.size() == num_rows;
		for (size_t i = 0; same && i < num_rows; ++i)
			same = m_safe_for[i] == m_bucket.items[i].response;
		if (!same) {
			m_safe_for.resize(num_rows);
			m_safe.assign(num_rows, 0);
			m_num_safe = 0;
			for (size_t i = 0; i < num_rows; ++i) {
				const detail::element::OutputResponse& r = m_bucket.items[i];
				m_safe_for[i] = r.response;
				ElementResponse* er = dynamic_cast<ElementResponse*>(r.response);
				if (er == 0 || er->ladrunoElement() == 0 || er->ladrunoElement() != r.element)
					continue;
				Element* e = er->ladrunoElement();
				if (e->isSubdomain())
					continue;
				if (e->ladrunoThreadSafeResponse(er->ladrunoResponseID())) {
					m_safe[i] = 1;
					m_num_safe++;
				}
			}
		}
		if (m_num_safe < 2)
			return 1;
		if (m_announced != n) {
			opserr << "LadrunoRecorder: collect of " << m_schema.name.c_str() << " threaded on " << n
			       << " threads: " << m_num_safe << " of " << (int)num_rows
			       << " rows in parallel (WP-307)\n";
			m_announced = n;
		}
		return n;
	}

	void ElementResultSource::evaluate(const detail::ProcessInfo& info, std::vector<double>& buffer)
	{
		// Byte-faithful port of the frozen recordResultsOnElements inner packing:
		//   for each element response in the bucket: getResponse(); copy its
		//   getInformation().getData() row into [i * NUM_COLUMNS .. +NUM_COLUMNS).
		const int num_columns = m_header.num_columns;
		const size_t num_rows = m_bucket.items.size();
		buffer.assign(num_rows * (size_t)num_columns, 0.0);

		// Ladruno WP-307: rows are disjoint, so the threaded walk writes the same
		// bytes as the serial one. Maximal runs of opted-in rows go to the
		// threads; every other row runs alone on this thread in its place.
		const int nThreads = (num_rows > 1) ? this->collectThreads(info) : 1;
		if (nThreads > 1) {
			m_row_size.assign(num_rows, num_columns);
			size_t i = 0;
			while (i < num_rows) {
				if (!m_safe[i]) {
					m_row_size[i] = collectRow(m_bucket.items[i].response, num_columns,
						buffer.data() + i * (size_t)num_columns);
					i++;
					continue;
				}
				size_t j = i;
				while (j < num_rows && m_safe[j])
					j++;
				CollectCtx ctx = { m_bucket.items.data(), buffer.data(), m_row_size.data(),
					num_columns, (int)i };
				ladruno_parallelFor((int)(j - i), nThreads, 64, &collectBody, &ctx, 0);
				i = j;
			}
			if (!m_size_warned) {
				for (size_t r = 0; r < num_rows; ++r) {
					if (m_row_size[r] == num_columns)
						continue;
					m_size_warned = true;
					opserr << "LadrunoRecorder warning: element "
					       << m_bucket.items[r].element->getTag()
					       << " in bucket " << m_bucket.dir_name.c_str()
					       << " returned " << m_row_size[r]
					       << " values but the bucket declares " << num_columns
					       << " columns; that row is NaN-filled"
					          " (further size mismatches in this bucket are not reported)\n";
					break;
				}
			}
			return;
		}

		for (size_t i = 0; i < num_rows; ++i) {
			detail::element::OutputResponse& current_response = m_bucket.items[i];
			current_response.response->getResponse();
			const Vector& current_data = current_response.response->getInformation().getData();
			if (current_data.Size() != num_columns) {
				// Ladruno: latched + actionable. The mismatch is a property of the
				// (element, bucket) pairing, so it recurs on every element on every
				// step; unlatched this printed the same anonymous line forever and
				// buried every other message. The row stays the declared width so
				// the dataset never desyncs. WP-163 (ROB-10): it is NaN-filled, not
				// zero-filled — a zero row was indistinguishable from a real zero.
				if (!m_size_warned) {
					m_size_warned = true;
					opserr << "LadrunoRecorder warning: element "
					       << current_response.element->getTag()
					       << " in bucket " << m_bucket.dir_name.c_str()
					       << " returned " << current_data.Size()
					       << " values but the bucket declares " << num_columns
					       << " columns; that row is NaN-filled"
					          " (further size mismatches in this bucket are not reported)\n";
				}
				const size_t row = i * (size_t)num_columns;
				for (int j = 0; j < num_columns; ++j)
					buffer[row + (size_t)j] = std::numeric_limits<double>::quiet_NaN();
				continue;
			}
			size_t offset = i * (size_t)num_columns;
			for (int j = 0; j < num_columns; ++j)
				buffer[offset + (size_t)j] = current_data[j];
		}
	}

} // namespace ladruno
