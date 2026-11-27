export function viewerHashBucket(value, bucketCount) {
  const bytes = new TextEncoder().encode(String(value ?? ""));
  let hash = 0;
  for (const byte of bytes) hash = (hash + byte) >>> 0;
  return hash % Math.max(1, Number(bucketCount) || 1);
}

export function decodeColumnar(payload) {
  if (!payload) return [];
  if (Array.isArray(payload)) return payload;
  if (Array.isArray(payload.rows) && !payload.columns) return payload.rows;
  const columns = payload.columns || [];
  const data = payload.data || [];
  if (payload.layout === "columnar-v1") {
    const rowCount = Number(payload.row_count) || Math.max(0, ...data.map(column => Array.isArray(column) ? column.length : 0));
    return Array.from({ length: rowCount }, (_, rowIndex) =>
      Object.fromEntries(columns.map((column, columnIndex) => [column, Array.isArray(data[columnIndex]) ? data[columnIndex][rowIndex] : null]))
    );
  }
  return data.map(row => Object.fromEntries(columns.map((column, index) => [column, row[index]])));
}

function normalizeDescriptor(value) {
  if (!value) return null;
  if (typeof value === "string") return { path: value };
  return value;
}

export class ComplexomeDataClient {
  constructor(manifestUrl) {
    this.manifestUrl = new URL(manifestUrl, window.location.href);
    this.baseUrl = new URL("./", this.manifestUrl);
    this.manifest = null;
    this.cache = new Map();
  }

  resolve(path) {
    const url = new URL(path, this.baseUrl);
    const checksum = this.manifest?.checksums?.[path];
    if (checksum) url.searchParams.set("cv", checksum.replace(/^sha256:/, ""));
    return url.href;
  }

  async fetchJSON(pathOrUrl) {
    const url = pathOrUrl instanceof URL ? pathOrUrl.href : this.resolve(pathOrUrl);
    if (this.cache.has(url)) return this.cache.get(url);
    const request = fetch(url, { credentials: "same-origin", cache: "no-cache" }).then(async response => {
      if (!response.ok) throw new Error(`Failed to load ${url} (${response.status})`);
      return response.json();
    });
    this.cache.set(url, request);
    return request;
  }

  async loadManifest() {
    if (!this.manifest) {
      this.manifest = await this.fetchJSON(this.manifestUrl);
      if (this.manifest.schema_version !== "complexome-viewer-v1") {
        throw new Error(`Unsupported viewer schema: ${this.manifest.schema_version || "missing"}`);
      }
    }
    return this.manifest;
  }

  async loadFile(name, { columnar = true } = {}) {
    const manifest = await this.loadManifest();
    const descriptor = normalizeDescriptor(manifest.files?.[name]);
    if (!descriptor) return [];
    const path = descriptor.path || descriptor.href;
    if (!path) return [];
    const payload = await this.fetchJSON(path);
    return columnar ? decodeColumnar(payload) : payload;
  }

  async loadShard(name, key) {
    const manifest = await this.loadManifest();
    const descriptor = normalizeDescriptor(manifest.files?.[name]);
    if (!descriptor?.path_template) return [];
    const bucket = viewerHashBucket(key, manifest.sharding.bucket_count);
    if (Array.isArray(descriptor.present_buckets) && !descriptor.present_buckets.includes(bucket)) return [];
    const width = descriptor.bucket_width || String(Math.max(0, manifest.sharding.bucket_count - 1)).length;
    const token = String(bucket).padStart(width, "0");
    const partCount = Number(descriptor.part_counts?.[String(bucket)] || 0);
    if (partCount > 0 && descriptor.part_path_template) {
      const partWidth = descriptor.part_width || 3;
      const paths = Array.from({ length: partCount }, (_, index) => descriptor.part_path_template
        .replace("{bucket}", token)
        .replace("{part}", String(index + 1).padStart(partWidth, "0")));
      const payloads = await Promise.all(paths.map((path) => this.fetchJSON(path)));
      return payloads.flatMap((payload) => decodeColumnar(payload));
    }
    const path = descriptor.path_template.replace("{bucket}", token);
    return decodeColumnar(await this.fetchJSON(path));
  }

  async bootstrap() {
    const manifest = await this.loadManifest();
    const [metadata, fractions, proteins, networkNodes, networkEdges, differentialFilterIndex] = await Promise.all([
      this.loadFile("metadata", { columnar: false }),
      this.loadFile("fractions"),
      this.loadFile("protein_index"),
      manifest.capabilities.network ? this.loadFile("network_nodes") : [],
      manifest.capabilities.network ? this.loadFile("network_edges") : [],
      manifest.capabilities.differential_results ? this.loadFile("differential_filter_index") : []
    ]);
    return { manifest, metadata, fractions, proteins, networkNodes, networkEdges, differentialFilterIndex };
  }
}

export async function inspectViewerBundle(manifestUrl) {
  const client = new ComplexomeDataClient(manifestUrl);
  return client.bootstrap();
}
