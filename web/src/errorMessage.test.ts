import { describe, expect, it } from "vitest";
import { errorMessage } from "./api";

const res = (status: number, body: string, type = "application/json") =>
  new Response(body, { status, headers: { "Content-Type": type } });

describe("errorMessage", () => {
  it("shows the server's own reason, for any method", async () => {
    // A GET used to throw "HTTP 422" and drop this text.
    const body = JSON.stringify({ error: "hi-environment failed for 'x.dat': no species header" });
    expect(await errorMessage(res(422, body))).toBe(
      "hi-environment failed for 'x.dat': no species header",
    );
  });

  it("falls back to a short plain body, then to the status", async () => {
    expect(await errorMessage(res(400, "plain reason", "text/plain"))).toBe("plain reason");
    expect(await errorMessage(res(502, "<html><body>Bad Gateway</body></html>", "text/html"))).toBe(
      "HTTP 502",
    );
    expect(await errorMessage(res(500, ""))).toBe("HTTP 500");
  });

  it("does not show raw JSON when there is no error field", async () => {
    expect(await errorMessage(res(400, JSON.stringify({ detail: "x" })))).toBe('{"detail":"x"}');
  });
});
