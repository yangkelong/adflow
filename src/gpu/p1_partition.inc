// Included at the end of the P1 flux_batch.cu. Use the original CPU-side
// tile lists, including all padding, and share the per-block scratch arrays.
namespace flux_batch {
Plan selectBlocks(const std::vector<unsigned char> &remote, bool interface) {
    auto select = [&](const std::vector<Tile> &tiles) {
        std::vector<Tile> selected;
        for(const auto &tile : tiles)
            if(bool(remote.at(tile.b))==interface) selected.push_back(tile);
        return upload(selected);
    };
    Plan group=plan;
    group.faces=select(faces);
    group.padded=select(padded);
    group.halo=select(halo);
    group.nodes=select(nodes);
    return group;
}
} // namespace flux_batch
