#pragma once

#include <cstddef>
#include <mpi.h>
#include <unordered_map>
#include <vector>

#include "dependency_graph.hpp"
#include "partition.hpp"

/**
 * @brief The links whose discharge has to cross between ranks, and the buffers for them.
 *
 * A cut edge is a link whose downstream link is owned by a different rank. The upstream
 * rank computes the series; the downstream rank needs it to form that child's inflow.
 *
 * partition.py assigns ranks in topological order, so every cut edge runs low rank ->
 * high rank and its validator rejects backward edges. Receiving from all lower ranks
 * then sending to all higher ones therefore cannot deadlock.
 *
 * All series crossing a given rank pair travel in ONE message, packed in increasing global
 * link index. Both sides derive that order from the partition, so no keys or tags per link
 * are needed and the two sides cannot disagree about the layout.
 */
struct BoundaryExchange {
    struct Peer {
        int                 rank = 0;   // the other end
        std::vector<size_t> links;      // global link indices, ascending
        size_t first_local = 0;   // local index of links[0]; group is contiguous from here
        std::vector<float>  previous_last;  // receive side: each link's last value in the previous chunk
        // Send slots, used round robin. A slot cannot be refilled until its own message
        // has left, so the count is how many chunks this rank may run ahead.
        // Receive side: two buffers, alternating by chunk, so the next chunk can arrive while this one solves.
        std::vector<std::vector<float>> buffers;   // [slot] of links.size() * n_steps
        std::vector<MPI_Request>        requests;  // [slot], MPI_REQUEST_NULL when idle
        std::vector<MPI_Request>        piece_requests[2];  // one per piece, for each of the two chunks in flight
        bool oversize_warned = false;   // the too-big-to-pipeline warning is printed once
    };

    std::vector<Peer> recv_from;  // lower ranks; their links are parents of links I own
    std::vector<Peer> send_to;    // higher ranks; my links are parents of links they own

    // True when most of this rank's links leave it
    bool direct_send = false;
    bool double_buffered() const { return direct_send && lookahead > 0; }

    struct RemoteSeries {
        const float* series = nullptr;  // discharge over this chunk
        float previous_last = 0.0f;     // last value in the previous chunk, 0 in the first chunk
    };

    // Global link index -> its received series. Only remote parents appear here, so it is
    // small: one entry per cut edge arriving at this rank.
    std::unordered_map<size_t, RemoteSeries> arrived;

    // Chunks a rank may run ahead of the rank below it: N send slots per peer, or 0 to
    // send blocking. A rank receives from every upstream peer before it solves anything,
    // so a chunk crosses the rank graph in series; more slots let a rank carry on while
    // its earlier sends are still in flight.
    //
    // The useful value is measured, not derived. It depends on rank count, chunk length
    // and topology, and wall clock rises again past the optimum, so sweep it.
    int lookahead = 1;

    bool empty() const { return recv_from.empty() && send_to.empty(); }
};

/**
 * @brief Longest chain of ranks a chunk must cross in series.
 *
 * Sets per-chunk latency; the useful lookahead is roughly half this.
 * Local: no MPI. Returns 1 for a single-rank partition.
 */
int RankGraphDepth(const Partition& part, const DependencyGraph& graph);

/**
 * @brief Works out which links cross which rank boundary.
 *
 * Derived from the partition and the graph, both already built. Nothing is read from disk
 * and no communication happens here.
 *
 * @param part This rank's partition.
 * @param graph The dependency graph, for child[].
 * @return The exchange plan for this rank.
 */
BoundaryExchange BuildBoundaryExchange(const Partition& part, const DependencyGraph& graph);

/**
 * @brief Receives every incoming boundary series for this chunk, before solving starts.
 *
 * Blocking, so a rank waiting on an upstream neighbour sleeps rather than spinning.
 *
 * With lookahead, the receives for the next chunk are posted before this returns, into
 * the other parity's buffer, so that transfer overlaps this chunk's solve.
 *
 * After this returns, every remote parent's series is in `arrived`, so a link with only
 * remote parents is genuinely ready and can be seeded like any headwater.
 *
 * @param ex The exchange plan; its buffers are filled.
 * @param n_steps Steps in this chunk.
 * @param chunk Index of this chunk, which selects the buffer parity.
 * @param next_n_steps Steps in the next chunk, or 0 after the last one.
 * @return Seconds spent blocked.
 */
double ReceiveBoundaries(BoundaryExchange& ex, size_t n_steps, size_t chunk, size_t next_n_steps);

/**
 * @brief Waits for the sends that read from the `results` buffer about to be reused.
 */
void WaitSends(BoundaryExchange& ex, int parity);

/**
 * @brief Sends this rank's outgoing boundary series once the chunk is solved.
 *
 * With lookahead the send is an MPI_Isend into slot `chunk % lookahead`, and this returns
 * immediately, so the rank moves on while the message is in flight. The wait happens on
 * the call that next needs that slot, i.e. `lookahead` chunks later.
 *
 * Without lookahead it is a plain MPI_Send. That is correct but lockstep, and above Intel
 * MPI's eager threshold (~256 KB, reached by a 7-day chunk) MPI_Send blocks until the
 * receiver posts its receive, so the ranks advance one at a time.
 *
 * Blocking sends, including any message too long for one MPI call, go straight from
 * `results`. Non-blocking sends copy first, since the next chunk overwrites `results`
 * while they are in flight -- except on a double-buffered rank, which sends every piece
 * non-blocking straight from `results[chunk % 2]` and waits before that buffer is reused.
 *
 * @param ex The exchange plan.
 * @param results This rank's solved series for this chunk, in local index space.
 * @param n_steps Steps in this chunk.
 * @param chunk Index of this chunk, which selects the send slot or buffer parity.
 */
void SendBoundaries(BoundaryExchange& ex,
                    const std::vector<float>& results,
                    size_t n_steps,
                    size_t chunk);

/**
 * @brief Waits for any outstanding non-blocking sends. Call once after the last chunk.
 *
 * MPI_Finalize must not be reached with requests still in flight, and the send buffers
 * must outlive their messages.
 */
void FinishBoundaries(BoundaryExchange& ex);
