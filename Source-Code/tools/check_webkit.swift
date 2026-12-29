// Optional, macOS: swift Source-Code/tools/check_webkit.swift 1440
// Runs only against this manual's generated pages. No remote request is needed.
import AppKit
import WebKit

func fail(_ message: String) -> Never {
    fputs(message + "\n", stderr)
    exit(1)
}

@MainActor final class ManualCheck: NSObject, WKNavigationDelegate {
    let site = URL(fileURLWithPath: #filePath).deletingLastPathComponent()
        .deletingLastPathComponent().deletingLastPathComponent()
    var pages = ["index.html", "Source-Code/index.html", "Source-Code/ipo.html",
                 "Source-Code/install.html", "Source-Code/coupling.html",
                 "Source-Code/inverse.html", "Source-Code/optimization.html",
                 "Source-Code/vmec.html", "Source-Code/desc.html", "Source-Code/t3d.html",
                 "Source-Code/sfincs.html", "Source-Code/io.html", "Source-Code/workflow.html"]
    var phase = "pages"

    func next(_ web: WKWebView) {
        let file = site.appendingPathComponent(pages.removeFirst())
        web.loadFileURL(file, allowingReadAccessTo: site)
    }
    func webView(_ web: WKWebView, didFail navigation: WKNavigation!, withError error: Error) {
        fail("Navigation failed: \(error)")
    }
    func webView(_ web: WKWebView, didFinish navigation: WKNavigation!) {
        DispatchQueue.main.asyncAfter(deadline: .now() + 0.18) {
            self.check(web)
        }
    }

    func check(_ web: WKWebView) {
        let test = """
        (() => {
          const q = s => document.querySelector(s), all = s => [...document.querySelectorAll(s)];
          let result = [];
          if(document.documentElement.scrollWidth > innerWidth + 1) result.push('page overflow');
          if(all('.side-toc h2').map(a=>a.innerText).join('/')!=='使用手册/功能介绍/程序模块' ||
             all('.side-toc li a').map(a=>a.innerText).join('/')!==
              'IMPS框架流程图/程序下载与编译/模块间数据交接/正向平衡-输运迭代/逆向平衡-输运求源/外嵌优化/VMEC/DESC/T3D/SFINCS/IMPS-IO')
              result.push('navigation');
          if(all('.side-toc a, .document math, .scheme a').some(a=>a.getBoundingClientRect().height<1))
              result.push('missing elements');
          if(q('.scheme')) {
            const overview=!!q('.assembly'), wide=q('.scheme').clientWidth>720;
            const boxes=all('.box').map(node=>node.getBoundingClientRect());
            if (boxes.length!==(overview?3:4) || (overview && (all('.wire').length!==4 || all('.extension').length!==2)))
                result.push('diagram nodes');
            for(let i=1;i<boxes.length;i++)
              if(wide ? boxes[i].left<=boxes[i-1].right : boxes[i].top<=boxes[i-1].bottom)
                result.push('diagram order');
            if(all('.scheme, .scheme .box,.wire span').some(n=>n.scrollWidth>n.clientWidth+1))
                result.push('diagram overflow');
            if(!wide && all('.wire').some(n=>{
              const head=getComputedStyle(n,'::after'), shaft=getComputedStyle(n,'::before');
              return Math.abs(parseFloat(head.left)+6-parseFloat(shaft.left)-1)>1;
            })) result.push('disconnected arrowhead');
            if(all('.wire span,.feedback span').some(n=>{
              let r=n.getBoundingClientRect();
              return boxes.some(b=>r.bottom>b.top && r.top<b.bottom && r.right>b.left && r.left<b.right);
            })) result.push('diagram labels');
            if (innerWidth<=768) q('h1').scrollIntoView();
          }
          if ('\(phase)'==='search' && !q('#results a[href="io.html#handoff"]')) result.push('search match');
          if ('\(phase)'==='hit' && (location.hash!=='#handoff' || !q('#handoff'))) result.push('anchor');
          return result;
        })()
        """
        web.evaluateJavaScript(test) { value, error in
            if let error { fail("Validation failed: \(error)") }
            guard let issues = value as? [String], issues.isEmpty else {
                fail("\(web.url?.lastPathComponent ?? "?"): \(String(describing: value))")
            }
            if let folder = ProcessInfo.processInfo.environment["IMPS_SCREENSHOTS"],
               let name = web.url?.deletingPathExtension().lastPathComponent,
               ["workflow","coupling","inverse","optimization"].contains(name) {
                let out = URL(fileURLWithPath: folder).appendingPathComponent("\(name)-\(Int(web.frame.width)).png")
                let cfg = WKSnapshotConfiguration()
                cfg.afterScreenUpdates = true
                cfg.snapshotWidth = NSNumber(value: Int(web.frame.width) / 2)
                web.takeSnapshot(with: cfg) { image, _ in
                    guard let data = image?.tiffRepresentation,
                          let png = NSBitmapImageRep(data: data)?.representation(using: .png, properties: [:])
                          else { fail("Cannot capture preview") }
                    do { try png.write(to: out, options: .withoutOverwriting) }
                    catch { fail("Cannot save preview: \(error)") }
                    self.advance(web)
                }
            } else { self.advance(web) }
        }
    }

    func advance(_ web: WKWebView) {
            if !self.pages.isEmpty { self.next(web); return }
            let command: String
            switch self.phase {
            case "pages":
                self.phase = "search"
                command = "document.querySelector('.side-search input').value='handoff';document.querySelector('.side-search').submit()"
            case "search":
                self.phase = "hit"
                command = "document.querySelector('#results a[href=\"io.html#handoff\"]').click()"
            default:
                print("Verified \(Int(web.frame.width)) px: 14 pages, four diagrams, navigation, search and result link.")
                exit(0)
            }
            web.evaluateJavaScript(command) { _, err in if let err { fail("Action failed: \(err)") } }
    }
}

guard CommandLine.arguments.count == 2, let width = Int(CommandLine.arguments[1]), width >= 320 else {
    fail("Usage: swift Source-Code/tools/check_webkit.swift WIDTH")
}
let app = NSApplication.shared
app.setActivationPolicy(.accessory)
let frame = NSRect(x: 0, y: 0, width: width, height: width <= 768 ? 1240 : 920)
let window = NSWindow(contentRect: frame, styleMask: [.borderless], backing: .buffered, defer: false)
let config = WKWebViewConfiguration()
config.websiteDataStore = .nonPersistent()
let web = WKWebView(frame: frame, configuration: config)
window.contentView = web
window.orderBack(nil)
MainActor.assumeIsolated {
    let checker = ManualCheck()
    web.navigationDelegate = checker
    checker.next(web)
    DispatchQueue.main.asyncAfter(deadline: .now() + 25) { fail("Timeout verifying handbook") }
    withExtendedLifetime((window, checker)) { app.run() }
}
